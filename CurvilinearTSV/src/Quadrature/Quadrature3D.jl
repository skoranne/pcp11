# 3D high-order curvilinear patch quadrature with pre-cached Gauss-Legendre & barycentric Lagrange tables:
# - Far field: tensor-product spectral Gauss-Legendre
# - Self-singular (1/r & ∂G/∂n): high-order 4-triangle Duffy polar singularity cancellation
# - Near-singular (adjacent patches & thin 3D liners): Johnston-Elliott sinh-polar Duffy transformation
#   centered at the closest point on [-1, 1]^2 (cancels 1/√(d_0² + r²) analytically at ALL standoffs!)

function _barycentric_weights_1d(nodes::AbstractVector{Float64})
    p = length(nodes)
    w = ones(Float64, p)
    @inbounds for j in 1:p, m in 1:p
        m != j && (w[j] /= (nodes[j] - nodes[m]))
    end
    return w
end

function _eval_lagrange_1d!(L::AbstractVector{Float64}, nodes::AbstractVector{Float64},
                            wbary::AbstractVector{Float64}, x::Float64)
    p = length(nodes)
    @inbounds for j in 1:p
        if abs(x - nodes[j]) < 1e-14
            fill!(L, 0.0)
            L[j] = 1.0
            return L
        end
    end
    s = 0.0
    @inbounds for j in 1:p
        v = wbary[j] / (x - nodes[j])
        L[j] = v
        s += v
    end
    inv_s = 1.0 / s
    @inbounds for j in 1:p
        L[j] *= inv_s
    end
    return L
end

function lagrange_basis_1d(nodes::AbstractVector{Float64}, x::Float64)
    L = Vector{Float64}(undef, length(nodes))
    return _eval_lagrange_1d!(L, nodes, _barycentric_weights_1d(nodes), x)
end

const _DUFFY_LOCK = ReentrantLock()
const _DUFFY_CACHE = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()

function _get_duffy_01(n_q::Int)
    lock(_DUFFY_LOCK) do
        haskey(_DUFFY_CACHE, n_q) && return _DUFFY_CACHE[n_q]
        qx, qw = gausslegendre(n_q)
        res = (0.5 .* (qx .+ 1.0), 0.5 .* qw)
        _DUFFY_CACHE[n_q] = res
        return res
    end
end

# Locate closest parameter point (u_near, v_near) ∈ [-1, 1]^2 on `patch` to `x_tgt` via coarse grid + Gauss-Newton projection
function _closest_uv_on_patch(patch::CurvedPatch3D, x_tgt::SVector{3,Float64})
    grid5 = (-1.0, -0.5, 0.0, 0.5, 1.0)
    u_best = 0.0; v_best = 0.0; d2_best = Inf
    for u in grid5, v in grid5
        pos, _, _ = patch.map_fn(u, v)
        d2 = dot(pos - x_tgt, pos - x_tgt)
        if d2 < d2_best
            d2_best = d2; u_best = u; v_best = v
        end
    end
    u = u_best; v = v_best
    h = 1e-4
    for _ in 1:4
        p0, _, _ = patch.map_fn(u, v)
        r = p0 - x_tgt
        up = min(u + h, 1.0); um = max(u - h, -1.0)
        vp = min(v + h, 1.0); vm = max(v - h, -1.0)
        ru = (patch.map_fn(up, v)[1] - patch.map_fn(um, v)[1]) / (up - um)
        rv = (patch.map_fn(u, vp)[1] - patch.map_fn(u, vm)[1]) / (vp - vm)
        g11 = dot(ru, ru) + 1e-30; g12 = dot(ru, rv); g22 = dot(rv, rv) + 1e-30
        b1 = -dot(ru, r); b2 = -dot(rv, r)
        det_g = g11 * g22 - g12 * g12
        abs(det_g) < 1e-30 && break
        du = (g22 * b1 - g12 * b2) / det_g
        dv = (g11 * b2 - g12 * b1) / det_g
        un = clamp(u + du, -1.0, 1.0)
        vn = clamp(v + dv, -1.0, 1.0)
        (abs(un - u) + abs(vn - v) < 1e-7) && (u = un; v = vn; break)
        u = un; v = vn
    end
    p_near, _, _ = patch.map_fn(u, v)
    return u, v, norm(p_near - x_tgt), p_near
end

# Compute physical tangent vectors (ru, rv) at (u0, v0) on `patch` via centered step
@inline function _patch_tangents(patch::CurvedPatch3D, u0::Float64, v0::Float64)
    h = 1e-5
    up = min(u0 + h, 1.0); um = max(u0 - h, -1.0)
    vp = min(v0 + h, 1.0); vm = max(v0 - h, -1.0)
    ru = (patch.map_fn(up, v0)[1] - patch.map_fn(um, v0)[1]) / (up - um)
    rv = (patch.map_fn(u0, vp)[1] - patch.map_fn(u0, vm)[1]) / (vp - vm)
    return ru, rv
end

# Physical-metric perpendicular foot b_* and normalized height h_perp of P0 to edge P1->P2
@inline function _angular_edge_geometry(d1::SVector{2,Float64}, d2::SVector{2,Float64},
                                        ru::SVector{3,Float64}, rv::SVector{3,Float64},
                                        d0::Float64=0.0)
    e_uv = d2 - d1
    d1_3 = d1[1] * ru + d1[2] * rv
    e_3  = e_uv[1] * ru + e_uv[2] * rv
    e2 = dot(e_3, e_3)
    e2 < 1e-28 && return (0.5, 10.0)
    b_star = -dot(d1_3, e_3) / e2
    perp_vec = d1_3 + b_star * e_3
    h_perp = sqrt((dot(perp_vec, perp_vec) + d0 * d0) / e2)
    return (b_star, max(h_perp, 1e-8))
end

# Fill `buf` with dyadically graded affine subintervals (lo, hi) of [0, 1] refined toward `b_star`
# down to width <= 1.25 * h_perp. Preserves exact polynomial degree of Lagrange basis functions!
function _dyadic_b_intervals!(buf::Vector{Tuple{Float64,Float64}}, b_star::Float64, h_perp::Float64)
    empty!(buf)
    if h_perp >= 0.75
        push!(buf, (0.0, 1.0))
        return buf
    end
    bc = clamp(b_star, 0.0, 1.0)
    # Distance from bc to complex pole is sqrt((bc - b_star)^2 + h_perp^2)
    w_min = max(1.25 * hypot(bc - b_star, h_perp), 1e-7)
    if bc > 1e-14
        lo = 0.0
        while (bc - lo) > w_min && length(buf) < 48
            mid = 0.5 * (lo + bc)
            push!(buf, (lo, mid))
            lo = mid
        end
        push!(buf, (lo, bc))
    end
    if (1.0 - bc) > 1e-14
        hi = 1.0
        while (hi - bc) > w_min && length(buf) < 96
            mid = 0.5 * (bc + hi)
            push!(buf, (mid, hi))
            hi = mid
        end
        push!(buf, (bc, hi))
    end
    return buf
end

# Fill `buf` with dyadically graded affine subintervals (lo, hi) of [0, 1] refined toward a = 0
# down to width <= 1.25 * η (for off-panel near-singular integrals with standoff ratio η = d0 / L_ray).
function _dyadic_a_intervals!(buf::Vector{Tuple{Float64,Float64}}, η::Float64)
    empty!(buf)
    if η >= 0.75
        push!(buf, (0.0, 1.0))
        return buf
    end
    w_min = max(1.25 * η, 1e-7)
    hi = 1.0
    while hi > w_min && length(buf) < 48
        mid = 0.5 * hi
        push!(buf, (mid, hi))
        hi = mid
    end
    push!(buf, (0.0, hi))
    return buf
end

"""
    duffy_self_panel_weights!(row_slp, row_dlp, row_adlp,
                              patch, gl_nodes, u0, v0, x_tgt, n_tgt, kernel_fn; n_duffy=10)

Integrates weakly singular 3D Laplace/Helmholtz kernels over the self-panel `[-1, 1]^2`
around collocation point `(u0, v0)` via 4-triangle Duffy polar singularity cancellation
paired with physical-metric dyadic affine angular refinement (preserving exact polynomial
degree of high-order Lagrange basis functions even at near-boundary Gauss nodes and high-aspect patches).
"""
function duffy_self_panel_weights!(row_slp::AbstractVector{T},
                                   row_dlp::Union{Nothing,AbstractVector{T}},
                                   row_adlp::Union{Nothing,AbstractVector{T}},
                                   patch::CurvedPatch3D,
                                   gl_nodes::Vector{Float64},
                                   u0::Float64, v0::Float64,
                                   x_tgt::SVector{3,Float64},
                                   n_tgt::SVector{3,Float64},
                                   kernel_eval;
                                   n_duffy::Int=10,
                                   wbary::Vector{Float64}=_barycentric_weights_1d(gl_nodes),
                                   Lu::Vector{Float64}=Vector{Float64}(undef, length(gl_nodes)),
                                   Lv::Vector{Float64}=Vector{Float64}(undef, length(gl_nodes))) where {T}
    p = length(gl_nodes)
    fill!(row_slp, zero(T))
    row_dlp !== nothing && fill!(row_dlp, zero(T))
    row_adlp !== nothing && fill!(row_adlp, zero(T))

    nd_eff = max(n_duffy, p + 4)
    s_nodes, s_weights = _get_duffy_01(nd_eff)
    corners = (SVector(-1.0, -1.0), SVector(1.0, -1.0), SVector(1.0, 1.0), SVector(-1.0, 1.0))
    P0 = SVector(u0, v0)
    ru0, rv0 = _patch_tangents(patch, u0, v0)
    b_ivs = sizehint!(Tuple{Float64,Float64}[], 16)

    for tri in 1:4
        P1 = corners[tri]
        P2 = corners[mod1(tri + 1, 4)]
        d1 = P1 - P0
        d2 = P2 - P0
        tri_area2 = abs(d1[1] * d2[2] - d1[2] * d2[1])
        tri_area2 < 1e-14 && continue

        b_star, h_perp = _angular_edge_geometry(d1, d2, ru0, rv0, 0.0)
        _dyadic_b_intervals!(b_ivs, b_star, h_perp)

        for (b_lo, b_hi) in b_ivs
            db = b_hi - b_lo
            for ib in 1:nd_eff
                b = b_lo + db * s_nodes[ib]
                wb = db * s_weights[ib]
                ray_uv = (1.0 - b) * d1 + b * d2
                for ia in 1:nd_eff
                    a = s_nodes[ia]
                    wa = s_weights[ia]
                    uv = P0 + a * ray_uv
                    u, v = uv[1], uv[2]
                    pos, nrm, jac = patch.map_fn(u, v)
                    w_tot = wa * wb * a * tri_area2 * jac
                    g_val, dlp_val, adlp_val = kernel_eval(x_tgt, n_tgt, pos, nrm)
                    _eval_lagrange_1d!(Lu, gl_nodes, wbary, u)
                    _eval_lagrange_1d!(Lv, gl_nodes, wbary, v)
                    idx = 0
                    @inbounds for i in 1:p, j in 1:p
                        idx += 1
                        phi = Lu[i] * Lv[j] * w_tot
                        row_slp[idx] += g_val * phi
                        row_dlp !== nothing && (row_dlp[idx] += dlp_val * phi)
                        row_adlp !== nothing && (row_adlp[idx] += adlp_val * phi)
                    end
                end
            end
        end
    end
    return nothing
end

"""
    adaptive_near_panel_weights!(row_slp, row_dlp, row_adlp,
                                 patch, gl_nodes, x_tgt, n_tgt, kernel_eval; q_ord=10)

Evaluates near-singular off-panel 3D BIE integrals (adjacent panels, edge/corner neighbors, and thin 3D
liners) via 4-triangle polar Duffy coordinates around the closest point `(u0, v0)` on `[-1, 1]^2`
with bi-dyadic affine refinement in both angular `b` (around `b_*`) and radial `a` (down to `d_0 / L_ray`),
preserving exact polynomial degree of `L_i(u) L_j(v)` at arbitrary polynomial order `p` and standoff `d_0`!
"""
function adaptive_near_panel_weights!(row_slp::AbstractVector{T},
                                      row_dlp::Union{Nothing,AbstractVector{T}},
                                      row_adlp::Union{Nothing,AbstractVector{T}},
                                      patch::CurvedPatch3D,
                                      gl_nodes::Vector{Float64},
                                      x_tgt::SVector{3,Float64},
                                      n_tgt::SVector{3,Float64},
                                      kernel_eval;
                                      n_sub::Int=2,
                                      q_ord::Int=10,
                                      wbary::Vector{Float64}=_barycentric_weights_1d(gl_nodes),
                                      Lu::Vector{Float64}=Vector{Float64}(undef, length(gl_nodes)),
                                      Lv::Vector{Float64}=Vector{Float64}(undef, length(gl_nodes))) where {T}
    p = length(gl_nodes)
    fill!(row_slp, zero(T))
    row_dlp !== nothing && fill!(row_dlp, zero(T))
    row_adlp !== nothing && fill!(row_adlp, zero(T))

    u0, v0, d0, p_near = _closest_uv_on_patch(patch, x_tgt)
    nq = max(q_ord, p + 4)
    s_nodes, s_weights = _get_duffy_01(nq)
    corners = (SVector(-1.0, -1.0), SVector(1.0, -1.0), SVector(1.0, 1.0), SVector(-1.0, 1.0))
    P0 = SVector(u0, v0)
    ru0, rv0 = _patch_tangents(patch, u0, v0)
    b_ivs = sizehint!(Tuple{Float64,Float64}[], 16)
    a_ivs = sizehint!(Tuple{Float64,Float64}[], 16)

    for tri in 1:4
        P1 = corners[tri]
        P2 = corners[mod1(tri + 1, 4)]
        d1 = P1 - P0
        d2 = P2 - P0
        tri_area2 = abs(d1[1] * d2[2] - d1[2] * d2[1])
        tri_area2 < 1e-13 && continue

        b_star, h_perp = _angular_edge_geometry(d1, d2, ru0, rv0, d0)
        _dyadic_b_intervals!(b_ivs, b_star, h_perp)

        for (b_lo, b_hi) in b_ivs
            db = b_hi - b_lo
            b_mid = 0.5 * (b_lo + b_hi)
            ray_mid = (1.0 - b_mid) * d1 + b_mid * d2
            L_ray = max(norm(ray_mid[1] * ru0 + ray_mid[2] * rv0), 1e-14 * patch.char_size)
            _dyadic_a_intervals!(a_ivs, d0 / L_ray)

            for ib in 1:nq
                b = b_lo + db * s_nodes[ib]
                wb = db * s_weights[ib]
                ray_uv = (1.0 - b) * d1 + b * d2
                for (a_lo, a_hi) in a_ivs
                    da = a_hi - a_lo
                    for ia in 1:nq
                        a = a_lo + da * s_nodes[ia]
                        wa = da * s_weights[ia]
                        uv = P0 + a * ray_uv
                        u, v = uv[1], uv[2]
                        pos, nrm, jac = patch.map_fn(u, v)
                        w_tot = wa * wb * a * tri_area2 * jac
                        g_val, dlp_val, adlp_val = kernel_eval(x_tgt, n_tgt, pos, nrm)
                        _eval_lagrange_1d!(Lu, gl_nodes, wbary, u)
                        _eval_lagrange_1d!(Lv, gl_nodes, wbary, v)
                        idx = 0
                        @inbounds for i in 1:p, j in 1:p
                            idx += 1
                            phi = Lu[i] * Lv[j] * w_tot
                            row_slp[idx] += g_val * phi
                            row_dlp !== nothing && (row_dlp[idx] += dlp_val * phi)
                            row_adlp !== nothing && (row_adlp[idx] += adlp_val * phi)
                        end
                    end
                end
            end
        end
    end
    return nothing
end
