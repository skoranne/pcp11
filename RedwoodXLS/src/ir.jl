# ============================================================================
# RedwoodXLS / ir.jl
# Author : Sandeep Koranne (C) 2026.
# Purpose: HLO / XLS-style typed SSA IR for the RedwoodXLS "JuliaXLS" data path.
#
# The IR is deliberately small and faithful to the XLS/XLA-HLO op surface:
#   - typed SSA values (f32/f16/i8/i32/b8 scalars & rank-N tensors)
#   - a builder that appends ops in SSA order
#   - `dot_general`, elementwise ops, `reduce`, `reshape`, `transpose`,
#     `custom-call` (the fused tile primitives) and `parameter`.
# ============================================================================

using LinearAlgebra
using Printf

# ---------------------------------------------------------------------------
# Types
# ---------------------------------------------------------------------------

const ELEM_BITS = Dict(
    :f32 => 32, :f16 => 16, :i32 => 32, :i8 => 8, :b8 => 8, :i1 => 1,
)

struct HloType
    elem::Symbol                     # :f32, :f16, :i32, :i8, :b8, :i1
    dims::NTuple                     # () for scalar, (L,d) for rank-2, ...
    HloType(e::Symbol, dims::NTuple=()) = (
        haskey(ELEM_BITS, e) || throw(ArgumentError("unknown element $e"));
        new(e, dims)
    )
end

scalar_type(e::Symbol)  = HloType(e)
tensor_type(e::Symbol, dims::Int...) = HloType(e, Tuple(dims))

Base.size(t::HloType)     = length(t.dims)
numel(t::HloType)         = isempty(t.dims) ? 1 : prod(t.dims)
Base.eltype(t::HloType)   = Julia_eltype(t.elem)

const _JULIA_TY = Dict(
    :f32 => Float32, :f16 => Float16, :i32 => Int32,
    :i8 => Int8, :b8 => Bool, :i1 => Bool,
)
function Julia_eltype(e::Symbol)
    get(_JULIA_TY, e, nothing) === nothing && throw(ArgumentError("no Julia type for $e"))
    _JULIA_TY[e]
end

Base.show(io::IO, t::HloType) = print(io, hlo_type_str(t))

hlo_type_str(t::HloType) = isempty(t.dims) ? string(t.elem) :
    string(t.elem, "[", join(string.(t.dims), ","), "]")

# ---------------------------------------------------------------------------
# Values (SSA)
# ---------------------------------------------------------------------------

struct Value
    id::String
    ty::HloType
    op::Symbol                        # :parameter, :dot_general, :multiply, ...
    args::Vector{Value}
    attrs::Dict{Symbol, Any}
    Value(id, ty, op, args, attrs) = new(id, ty, op, args, attrs)
end

Base.show(io::IO, v::Value) = print(io, "$(v.id) = $(v.op)::$(hlo_type_str(v.ty))")

# ---------------------------------------------------------------------------
# Module
# ---------------------------------------------------------------------------

struct HloModule
    name::String
    params::Vector{Value}
    ops::Vector{Value}                # SSA order (topological)
    root::Value
    HloModule(name) = new(name, Value[], Value[], nothing)
end

# ---------------------------------------------------------------------------
# Builder
# ---------------------------------------------------------------------------

struct Builder
    mod::HloModule
    Builder(name) = Builder(HloModule(name))
end
Builder() = Builder("redwood")

function new_id(b::Builder)
    n = length(b.mod.params) + length(b.mod.ops)
    return "n$(n)"
end

function addop!(b::Builder, op::Symbol, ty::HloType, args::Vector{Value};
                attrs::Dict{Symbol, Any} = Dict{Symbol, Any}())
    v = Value(new_id(b), ty, op, args, attrs)
    push!(b.mod.ops, v)
    return v
end

function parameter(b::Builder, name::String, ty::HloType)
    v = Value(name, ty, :parameter, Value[], Dict{Symbol, Any}())
    push!(b.mod.params, v)
    return v
end

# ---- elementwise sugar ----
multiply(b,a,c;ty) = addop!(b, :multiply,   ty, [a, c])
add(b,a,c;ty)      = addop!(b, :add,        ty, [a, c])
subtract(b,a,c;ty) = addop!(b, :subtract,   ty, [a, c])
tanhf(b,a;ty)      = addop!(b, :tanh,       ty, [a])
sigmoid(b,a;ty)    = addop!(b, :sigmoid,    ty, [a])
expf(b,a;ty)       = addop!(b, :exp,        ty, [a])
softplus(b,a;ty)   = addop!(b, :softplus,   ty, [a])
clampf(b,a;lo,hi)  = addop!(b, :clamp,      ty, [a],
                            attrs=Dict(:lo=>lo, :hi=>hi))
convert_(b,a;ty)   = addop!(b, :convert,    ty, [a])
reshape_(b,a;ty)   = addop!(b, :reshape,    ty, [a])
transpose_(b,a;ty, perm) = addop!(b, :transpose, ty, [a], attrs=Dict(:perm=>perm))
broadcast(b,a;ty)  = addop!(b, :broadcast,  ty, [a])
reduce_(b,a;ty, axis) = addop!(b, :reduce, ty, [a], attrs=Dict(:axis=>axis))

# dot_general(a, b; contracting, batch) -> a[...,L,d] x b[...,d,R]
function dot_general(b, a, c; ty,
                     lhs_contract, rhs_contract, batch=())
    addop!(b, :dot_general, ty, [a, c],
        attrs = Dict(:lhs_contracting=>lhs_contract,
                     :rhs_contracting=>rhs_contract,
                     :batch=>batch))
end

# custom-call: the fused Redwood tile primitive. `target` is the tile op name,
# e.g. :gdn_fwd_step, :gdn_bwd_step, :gdn_parallel_fwd, :gdn_parallel_bwd.
function custom_call(b, target::Symbol, out::HloType, args::Vector{Value};
                     attrs::Dict{Symbol, Any} = Dict{Symbol, Any}())
    a = copy(attrs); a[:target] = string(target)
    addop!(b, :custom-call, out, args, attrs = a)
end
