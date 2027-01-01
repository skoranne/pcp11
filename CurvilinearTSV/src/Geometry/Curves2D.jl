# 2D smooth C^∞ curvilinear contours (including exact outward normal OffsetCurve2D) and 3D base surfaces.

module Geometry
using StaticArrays

abstract type AbstractCurve2D end

"""
    Circle2D(center, R)

Circular contour of radius `R` centered at `center` (CCW parameterization).
"""
struct Circle2D <: AbstractCurve2D
    center::SVector{2,Float64}
    R::Float64
end
Circle2D(center::SVector{2,Float64}, R::Real) = Circle2D(center, Float64(R))
Circle2D(cx::Real, cy::Real, R::Real) = Circle2D(SVector{2,Float64}(cx, cy), Float64(R))
Circle2D(R::Real) = Circle2D(0.0, 0.0, R)

"""
    Ellipse2D(center, a, b, theta0=0.0)

Rotated ellipse with semi-axes `(a, b)` and rotation angle `theta0`.
"""
struct Ellipse2D <: AbstractCurve2D
    center::SVector{2,Float64}
    a::Float64
    b::Float64
    theta0::Float64
end
Ellipse2D(center::SVector{2,Float64}, a::Real, b::Real, theta0::Real=0.0) =
    Ellipse2D(center, Float64(a), Float64(b), Float64(theta0))
Ellipse2D(cx::Real, cy::Real, a::Real, b::Real, theta0::Real=0.0) =
    Ellipse2D(SVector{2,Float64}(cx, cy), Float64(a), Float64(b), Float64(theta0))
Ellipse2D(a::Real, b::Real) = Ellipse2D(0.0, 0.0, a, b, 0.0)

"""
    Teardrop2D(center, R, h[, theta0=0.0])
    Teardrop2D(R0; cy=1.0, alpha=0.35, theta0=0.0, center=(0.0, 0.0))

Smooth teardrop contour `r(θ) = R + (h/2)(1 - cos(θ))` rotated by `theta0` around `center`
(optional `cy` y-aspect scaling, default `1.0`).
"""
struct Teardrop2D <: AbstractCurve2D
    center::SVector{2,Float64}
    R::Float64
    h::Float64
    theta0::Float64
    cy::Float64
end
Teardrop2D(center::SVector{2,Float64}, R::Real, h::Real, theta0::Real=0.0, cy::Real=1.0) =
    Teardrop2D(center, Float64(R), Float64(h), Float64(theta0), Float64(cy))
Teardrop2D(cx::Real, cy_pos::Real, R::Real, h::Real) =
    Teardrop2D(SVector{2,Float64}(cx, cy_pos), Float64(R), Float64(h), 0.0, 1.0)
Teardrop2D(R::Real, h::Real) = Teardrop2D(0.0, 0.0, R, h)
function Teardrop2D(R0::Real; cy::Real=1.0, alpha::Real=0.35, theta0::Real=0.0, center=(0.0, 0.0))
    cvec = SVector{2,Float64}(Float64(center[1]), Float64(center[2]))
    return Teardrop2D(cvec, Float64(R0), Float64(alpha) * Float64(R0), Float64(theta0), Float64(cy))
end

"""
    FourierStar2D(center, R, coefficients)

Star-shaped contour `r(θ) = R + Σ_k c_k cos(k θ)`.
"""
struct FourierStar2D <: AbstractCurve2D
    center::SVector{2,Float64}
    R::Float64
    coefficients::SVector{<:Any,Float64}
end
FourierStar2D(center::SVector{2,Float64}, R::Real, coefficients::AbstractVector{<:Real}) =
    FourierStar2D(center, Float64(R), SVector{length(coefficients),Float64}(coefficients))
FourierStar2D(cx::Real, cy::Real, R::Real, coefficients::AbstractVector{<:Real}) =
    FourierStar2D(SVector{2,Float64}(cx, cy), Float64(R), SVector{length(coefficients),Float64}(coefficients))
FourierStar2D(R::Real, coefficients::AbstractVector{<:Real}) =
    FourierStar2D(0.0, 0.0, R, coefficients)

"""
    OffsetCurve2D(base, offset)

True constant-thickness outward normal offset contour `y(t) = x(t) + offset * n(t)` of any smooth CCW
`AbstractCurve2D` (`1 + offset * κ(t) > 0` guarantees a smooth diffeomorphic curve without cusps).
"""
struct OffsetCurve2D{C<:AbstractCurve2D} <: AbstractCurve2D
    base::C
    offset::Float64
    center::SVector{2,Float64}
end
function OffsetCurve2D(base::C, offset::Real) where {C<:AbstractCurve2D}
    c = hasproperty(base, :center) ? base.center : SVector(0.0, 0.0)
    return OffsetCurve2D{C}(base, Float64(offset), c)
end

# Parametric 3-jet (x, x', x'', x''') for exact analytical OffsetCurve2D curvature & Kress quadrature
_radial_jet3(c::Circle2D, θ::Float64) = (c.R, 0.0, 0.0, 0.0)
_radial_jet3(c::Teardrop2D, θ::Float64) =
    (c.R + 0.5 * c.h * (1.0 - cos(θ)), 0.5 * c.h * sin(θ), 0.5 * c.h * cos(θ), -0.5 * c.h * sin(θ))
function _radial_jet3(c::FourierStar2D, θ::Float64)
    r, dr, ddr, dddr = c.R, 0.0, 0.0, 0.0
    for (k, ck) in enumerate(c.coefficients)
        sk, ck_t = sin(k * θ), cos(k * θ)
        r    += ck * ck_t
        dr   -= k * ck * sk
        ddr  -= (k * k) * ck * ck_t
        dddr += (k * k * k) * ck * sk
    end
    return (r, dr, ddr, dddr)
end

function curve_jet3(c::Union{Circle2D,FourierStar2D}, θ::Float64)
    r, dr, ddr, dddr = _radial_jet3(c, θ)
    er = SVector(cos(θ), sin(θ))
    eθ = SVector(-sin(θ), cos(θ))
    x    = c.center + r * er
    dx   = dr * er + r * eθ
    ddx  = (ddr - r) * er + 2.0 * dr * eθ
    dddx = (dddr - 3.0 * dr) * er + (3.0 * ddr - r) * eθ
    return (x, dx, ddx, dddr == 0.0 && dr == 0.0 && ddr == 0.0 ? -r * eθ : dddx)
end

function curve_jet3(c::Teardrop2D, θ::Float64)
    r, dr, ddr, dddr = _radial_jet3(c, θ)
    er = SVector(cos(θ), sin(θ))
    eθ = SVector(-sin(θ), cos(θ))
    p0   = r * er
    dp0  = dr * er + r * eθ
    ddp0 = (ddr - r) * er + 2.0 * dr * eθ
    dddp0 = (dddr - 3.0 * dr) * er + (3.0 * ddr - r) * eθ
    if c.cy == 1.0 && c.theta0 == 0.0
        return (c.center + p0, dp0, ddp0, dddp0)
    end
    c0, s0 = cos(c.theta0), sin(c.theta0)
    xf(v) = begin
        u1, u2 = v[1], c.cy * v[2]
        SVector(c0 * u1 - s0 * u2, s0 * u1 + c0 * u2)
    end
    return (c.center + xf(p0), xf(dp0), xf(ddp0), xf(dddp0))
end

function curve_jet3(c::Ellipse2D, θ::Float64)
    c0, s0 = cos(c.theta0), sin(c.theta0)
    rot(u, v) = SVector(c0 * u - s0 * v, s0 * u + c0 * v)
    ct, st = cos(θ), sin(θ)
    return (c.center + rot(c.a * ct, c.b * st),
            rot(-c.a * st, c.b * ct),
            rot(-c.a * ct, -c.b * st),
            rot(c.a * st, -c.b * ct))
end

function curve_derivatives(c::Union{Circle2D,Ellipse2D,Teardrop2D,FourierStar2D}, θ::Float64)
    x, dx, ddx, _ = curve_jet3(c, θ)
    return (x, dx, ddx)
end

function curve_derivatives(oc::OffsetCurve2D, θ::Float64)
    x, dx, ddx, dddx = curve_jet3(oc.base, θ)
    d = oc.offset
    s2 = dx[1]^2 + dx[2]^2
    s = sqrt(s2)
    s3 = s2 * s
    n = SVector(dx[2], -dx[1]) / s
    cr = dx[1] * ddx[2] - dx[2] * ddx[1]      # x' × x''
    κ = cr / s3
    # κ'(t) = (x' × x''') / s^3 - 3 (x' × x'') (x' ⋅ x'') / s^5
    cr3 = dx[1] * dddx[2] - dx[2] * dddx[1]
    dp = dx[1] * ddx[1] + dx[2] * ddx[2]
    dκ = cr3 / s3 - 3.0 * cr * dp / (s3 * s2)
    reg = 1.0 + d * κ
    y = x + d * n
    dy = reg * dx
    ddy = reg * ddx + (d * dκ) * dx
    return (y, dy, ddy)
end

function curve_jet3(oc::OffsetCurve2D, θ::Float64)
    y, dy, ddy = curve_derivatives(oc, θ)
    # 3rd derivative via high-order central step only if nested OffsetCurve2D(OffsetCurve2D(...)) is built
    eps_h = 1e-5
    _, _, ddy_p = curve_derivatives(oc, θ + eps_h)
    _, _, ddy_m = curve_derivatives(oc, θ - eps_h)
    return (y, dy, ddy, (ddy_p - ddy_m) / (2.0 * eps_h))
end

const eval_jet = curve_derivatives

"""
    verify_offset_regularity(curve, offset; N_check=256) -> (is_regular::Bool, min_factor::Float64)

Checks the parallel-curve regularity factor `1 + offset * κ(t) > 0` across `N_check` samples.
"""
function verify_offset_regularity(curve::AbstractCurve2D, offset::Real; N_check::Int=256)
    d = Float64(offset)
    min_fac = Inf
    for j in 0:(N_check - 1)
        θ = 2pi * j / N_check
        _, dx, ddx = curve_derivatives(curve, θ)
        s = hypot(dx[1], dx[2])
        κ = (dx[1] * ddx[2] - dx[2] * ddx[1]) / (s^3)
        fac = 1.0 + d * κ
        fac < min_fac && (min_fac = fac)
    end
    return (min_fac > 1e-6, min_fac)
end
verify_offset_regularity(oc::OffsetCurve2D; N_check::Int=256) =
    verify_offset_regularity(oc.base, oc.offset; N_check=N_check)

function sample_circle_2d(circle::Circle2D, n::Int)
    θs = LinRange(0, 2π, n + 1)[1:end-1]
    return [SVector{2,Float64}(circle.center[1] + circle.R * cos(θ),
                               circle.center[2] + circle.R * sin(θ)) for θ in θs]
end

function sample_ellipse_2d(ellipse::Ellipse2D, n::Int)
    θs = LinRange(0, 2π, n + 1)[1:end-1]
    return [curve_derivatives(ellipse, Float64(θ))[1] for θ in θs]
end

function sample_teardrop_2d(teardrop::Teardrop2D, n::Int)
    θs = LinRange(0, 2π, n + 1)[1:end-1]
    return [curve_derivatives(teardrop, Float64(θ))[1] for θ in θs]
end

function sample_offset_2d(oc::OffsetCurve2D, n::Int)
    θs = LinRange(0, 2π, n + 1)[1:end-1]
    return [curve_derivatives(oc, Float64(θ))[1] for θ in θs]
end

# 3D base surface types & Fibonacci sphere sampler
abstract type AbstractSurface3D end

struct Sphere3D <: AbstractSurface3D
    center::SVector{3,Float64}
    R::Float64
end
Sphere3D(center::SVector{3,Float64}, R::Real) = Sphere3D(center, Float64(R))
Sphere3D(cx::Real, cy::Real, cz::Real, R::Real) = Sphere3D(SVector{3,Float64}(cx, cy, cz), Float64(R))
Sphere3D(R::Real; center=(0.0, 0.0, 0.0)) =
    Sphere3D(SVector{3,Float64}(Float64(center[1]), Float64(center[2]), Float64(center[3])), Float64(R))

"""
    sample_sphere_3d(sphere, n)

Sample `n` quasi-uniform points on a sphere surface using the golden-angle Fibonacci spiral.
"""
function sample_sphere_3d(sphere::Sphere3D, n::Int)
    pts = Vector{SVector{3,Float64}}(undef, n)
    golden_angle = π * (3.0 - sqrt(5.0))
    for i in 1:n
        z = 1.0 - 2.0 * (i - 0.5) / n
        φ = golden_angle * (i - 1)
        r = sqrt(max(1.0 - z^2, 0.0))
        pts[i] = SVector{3,Float64}(sphere.center[1] + sphere.R * r * cos(φ),
                                    sphere.center[2] + sphere.R * r * sin(φ),
                                    sphere.center[3] + sphere.R * z)
    end
    return pts
end

include("BoundaryConditions.jl")
include("Structures.jl")

export AbstractCurve2D, Circle2D, Ellipse2D, Teardrop2D, FourierStar2D, OffsetCurve2D
export curve_derivatives, curve_jet3, eval_jet, verify_offset_regularity
export sample_circle_2d, sample_ellipse_2d, sample_teardrop_2d, sample_offset_2d
export AbstractSurface3D, Sphere3D, sample_sphere_3d
export AbstractBoundaryCondition, DirichletBC, NeumannBC, DielectricInterfaceBC, DepletionFreeBoundaryBC, PortSpec
export TSVMaterialStack, eps_ox, eps_si, eps_ild, thermal_voltage, fermi_potential, complex_eps_si
export CladdedTSV2D, HBMTSVArray2D, build_hbm_gsg_array, build_hbm_differential_array, build_hbm_4x4_staggered_array

end # module Geometry
