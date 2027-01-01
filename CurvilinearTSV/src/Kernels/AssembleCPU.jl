# Tiled multithreaded CPU BIE operator assembly & matrix-free matvec:
# - Circulant O(N) fast path for Circle2D self-blocks
# - Spectral Martensen-Kussmaul / Kress log-singularity splitting for Laplace & Modified-Helmholtz (60 GHz skin effect)
# - Cached Fourier-upsampled close-evaluation across sub-50 nm liners
# - Multithreaded 3D curvilinear assembly with true patch bounding radius and distance-graded near-panel quadrature

function assemble_slp_2d(tgt::DiscretizedCurve2D, src::DiscretizedCurve2D,
                         backend::CPUBackend=CPUBackend();
                         self_curve::Bool=(tgt === src))
    M, N = tgt.N, src.N
    V = Matrix{Float64}(undef, M, N)
    if self_curve
        W_kress = kress_log_weights(N)
        dt = 2pi / N
        # Exact circulant O(N) fast path on Circle2D: |x_i - x_j| / (2|sin((t_i - t_j)/2)|) == R everywhere!
        if src.curve isa Circle2D
            R = src.curve.R
            c_shift = -INV_2PI * log(R) * dt
            row1 = [(W_kress[k] + c_shift) * R for k in 1:N]
            @inbounds for j in 1:N, i in 1:M
                V[i, j] = row1[mod(i - j, N) + 1]
            end
            return V
        end
        @inbounds for i in 1:M
            xi = tgt.pts[i]
            ti = tgt.t[i]
            for j in 1:N
                if i == j
                    l_smooth = -INV_2PI * log(src.speeds[j])
                    V[i, j] = (W_kress[1] + dt * l_smooth) * src.speeds[j]
                else
                    d = norm(xi - src.pts[j])
                    s_sin = 2.0 * abs(sin(0.5 * (ti - src.t[j])))
                    l_smooth = -INV_2PI * log(d / s_sin)
                    k_idx = mod(i - j, N) + 1
                    V[i, j] = (W_kress[k_idx] + dt * l_smooth) * src.speeds[j]
                end
            end
        end
        return V
    end

    ups = close_eval_upsample_factor(tgt.pts, src)
    if ups > 1
        src_fine = discretize(src.curve, N * ups)
        P = fourier_upsample_matrix(N, ups)
        V_fine = Matrix{Float64}(undef, M, src_fine.N)
        _assemble_slp_2d_tiled!(V_fine, tgt.pts, src_fine.pts, src_fine.weights, backend.tile_size, backend.threaded)
        mul!(V, V_fine, P)
    else
        _assemble_slp_2d_tiled!(V, tgt.pts, src.pts, src.weights, backend.tile_size, backend.threaded)
    end
    return V
end

function _assemble_slp_2d_tiled!(V::Matrix{Float64},
                                 tpts::Vector{SVector{2,Float64}},
                                 spts::Vector{SVector{2,Float64}},
                                 swts::Vector{Float64},
                                 B::Int, threaded::Bool=true)
    M, N = length(tpts), length(spts)
    iblocks = collect(1:B:M)
    if threaded && M * N >= 4096 && Threads.nthreads() > 1
        Threads.@threads for bi in eachindex(iblocks)
            i0 = iblocks[bi]; i1 = min(i0 + B - 1, M)
            @inbounds for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    yj = spts[j]; wj = swts[j]
                    for i in i0:i1
                        V[i, j] = green_laplace_2d(tpts[i], yj) * wj
                    end
                end
            end
        end
    else
        @inbounds for i0 in iblocks
            i1 = min(i0 + B - 1, M)
            for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    yj = spts[j]; wj = swts[j]
                    for i in i0:i1
                        V[i, j] = green_laplace_2d(tpts[i], yj) * wj
                    end
                end
            end
        end
    end
    return V
end

function assemble_adlp_2d(tgt::DiscretizedCurve2D, src::DiscretizedCurve2D,
                          backend::CPUBackend=CPUBackend();
                          self_curve::Bool=(tgt === src))
    M, N = tgt.N, src.N
    K = Matrix{Float64}(undef, M, N)
    if self_curve
        if src.curve isa Circle2D
            fill!(K, -INV_4PI * (2pi / N))
            return K
        end
        @inbounds for i in 1:M
            xi, nxi = tgt.pts[i], tgt.normals[i]
            for j in 1:N
                if i == j
                    K[i, j] = -INV_4PI * tgt.curvatures[i] * src.weights[j]
                else
                    K[i, j] = adlp_laplace_2d(xi, nxi, src.pts[j]) * src.weights[j]
                end
            end
        end
        return K
    end

    ups = close_eval_upsample_factor(tgt.pts, src)
    if ups > 1
        src_fine = discretize(src.curve, N * ups)
        P = fourier_upsample_matrix(N, ups)
        K_fine = Matrix{Float64}(undef, M, src_fine.N)
        _assemble_adlp_2d_tiled!(K_fine, tgt.pts, tgt.normals, src_fine.pts, src_fine.weights, backend.tile_size, backend.threaded)
        mul!(K, K_fine, P)
    else
        _assemble_adlp_2d_tiled!(K, tgt.pts, tgt.normals, src.pts, src.weights, backend.tile_size, backend.threaded)
    end
    return K
end

function _assemble_adlp_2d_tiled!(K::Matrix{Float64},
                                  tpts::Vector{SVector{2,Float64}},
                                  tnrms::Vector{SVector{2,Float64}},
                                  spts::Vector{SVector{2,Float64}},
                                  swts::Vector{Float64},
                                  B::Int, threaded::Bool=true)
    M, N = length(tpts), length(spts)
    iblocks = collect(1:B:M)
    if threaded && M * N >= 4096 && Threads.nthreads() > 1
        Threads.@threads for bi in eachindex(iblocks)
            i0 = iblocks[bi]; i1 = min(i0 + B - 1, M)
            @inbounds for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    yj = spts[j]; wj = swts[j]
                    for i in i0:i1
                        K[i, j] = adlp_laplace_2d(tpts[i], tnrms[i], yj) * wj
                    end
                end
            end
        end
    else
        @inbounds for i0 in iblocks
            i1 = min(i0 + B - 1, M)
            for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    yj = spts[j]; wj = swts[j]
                    for i in i0:i1
                        K[i, j] = adlp_laplace_2d(tpts[i], tnrms[i], yj) * wj
                    end
                end
            end
        end
    end
    return K
end

function assemble_dlp_2d(tgt::DiscretizedCurve2D, src::DiscretizedCurve2D,
                         backend::CPUBackend=CPUBackend();
                         self_curve::Bool=(tgt === src))
    M, N = tgt.N, src.N
    K = Matrix{Float64}(undef, M, N)
    if self_curve
        if src.curve isa Circle2D
            fill!(K, -INV_4PI * (2pi / N))
            return K
        end
        @inbounds for i in 1:M
            xi = tgt.pts[i]
            for j in 1:N
                if i == j
                    K[i, j] = -INV_4PI * src.curvatures[j] * src.weights[j]
                else
                    K[i, j] = dlp_laplace_2d(xi, src.pts[j], src.normals[j]) * src.weights[j]
                end
            end
        end
        return K
    end
    ups = close_eval_upsample_factor(tgt.pts, src)
    if ups > 1
        src_fine = discretize(src.curve, N * ups)
        P = fourier_upsample_matrix(N, ups)
        K_fine = Matrix{Float64}(undef, M, src_fine.N)
        @inbounds for j in 1:src_fine.N, i in 1:M
            K_fine[i, j] = dlp_laplace_2d(tgt.pts[i], src_fine.pts[j], src_fine.normals[j]) * src_fine.weights[j]
        end
        mul!(K, K_fine, P)
    else
        @inbounds for j in 1:N, i in 1:M
            K[i, j] = dlp_laplace_2d(tgt.pts[i], src.pts[j], src.normals[j]) * src.weights[j]
        end
    end
    return K
end

function tiled_slp_matvec_2d(tpts::Vector{SVector{2,Float64}},
                             spts::Vector{SVector{2,Float64}},
                             swts::Vector{Float64},
                             x::Vector{Float64},
                             backend::CPUBackend=CPUBackend())
    M, N = length(tpts), length(spts)
    y = zeros(Float64, M)
    B = backend.tile_size
    iblocks = collect(1:B:M)
    if backend.threaded && M * N >= 4096 && Threads.nthreads() > 1
        Threads.@threads for bi in eachindex(iblocks)
            i0 = iblocks[bi]; i1 = min(i0 + B - 1, M)
            @inbounds for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    sj = spts[j]; wx = swts[j] * x[j]
                    for i in i0:i1
                        y[i] += green_laplace_2d(tpts[i], sj) * wx
                    end
                end
            end
        end
    else
        @inbounds for i0 in iblocks
            i1 = min(i0 + B - 1, M)
            for j0 in 1:B:N
                j1 = min(j0 + B - 1, N)
                for j in j0:j1
                    sj = spts[j]; wx = swts[j] * x[j]
                    for i in i0:i1
                        y[i] += green_laplace_2d(tpts[i], sj) * wx
                    end
                end
            end
        end
    end
    return y
end

"""
    assemble_modified_helmholtz_2d(dc::DiscretizedCurve2D, gamma::ComplexF64, backend::CPUBackend=CPUBackend())
        -> (V_gamma, K_gamma)

Assembles the 2D eddy-current / skin-effect Modified-Helmholtz (`(∇² - γ²) E_z = 0`, `γ = √(i ω μ σ)`)
single-layer `V_gamma` (`G_γ(r) = (1/2π) K_0(γ r)`, `green_modified_helmholtz_2d`) and double-layer `K_gamma`
(`dlp_modified_helmholtz_2d`) on `dc` using exact Martensen-Kussmaul / Kress logarithmic singularity splitting.
"""
function assemble_modified_helmholtz_2d(dc::DiscretizedCurve2D, gamma::ComplexF64,
                                        ::CPUBackend=CPUBackend())
    N = dc.N
    W_kress = kress_log_weights(N)
    dt = 2pi / N
    γ_em = Float64(Base.MathConstants.eulergamma)
    V = Matrix{ComplexF64}(undef, N, N)
    K = Matrix{ComplexF64}(undef, N, N)

    @inbounds for i in 1:N
        xi = dc.pts[i]; ti = dc.t[i]
        for j in 1:N
            sj = dc.speeds[j]
            if i == j
                # Exact diagonal limit of (1/2π)[K_0(γ r) + I_0(γ r) ln(2|sin((t_i-t_j)/2)|)] as t_j -> t_i
                r_diag = -INV_2PI * (log(0.5 * gamma * sj) + γ_em)
                V[i, j] = (W_kress[1] + dt * r_diag) * sj
                K[i, j] = -INV_4PI * dc.curvatures[j] * dc.weights[j]
            else
                dvec = xi - dc.pts[j]
                r = norm(dvec)
                z = gamma * r
                s_sin = 2.0 * abs(sin(0.5 * (ti - dc.t[j])))
                k_idx = mod(i - j, N) + 1
                i0 = besseli(0, z)
                i1 = besseli(1, z)
                # Use green_modified_helmholtz_2d & dlp_modified_helmholtz_2d with Kress log-split remainder!
                g_raw = green_modified_helmholtz_2d(xi, dc.pts[j], gamma)
                v_rem = g_raw + INV_2PI * i0 * log(s_sin)
                V[i, j] = (W_kress[k_idx] * i0 + dt * v_rem) * sj

                k_raw = dlp_modified_helmholtz_2d(xi, dc.pts[j], dc.normals[j], gamma)
                dn_over_r = dot(dvec, dc.normals[j]) / r
                k_sing_factor = -gamma * i1 * dn_over_r
                k_rem = k_raw + INV_2PI * k_sing_factor * log(s_sin)
                K[i, j] = (W_kress[k_idx] * k_sing_factor + dt * k_rem) * sj
            end
        end
    end
    return V, K
end

"""
    assemble_bie_3d(tgt::SurfaceMesh3D, src::SurfaceMesh3D, backend::CPUBackend=CPUBackend();
                    need_dlp=false, need_adlp=false, n_duffy=12, near_ratio=1.5,
                    k_wave=nothing)

Assembles 3D curvilinear BIE matrices (`V`, optional `D`, optional `A`) using:
- High-order Duffy 4-triangle singularity cancellation on self-panels;
- Distance-graded adaptive `n_sub × n_sub` Gauss-Legendre subdivision on adjacent / near-singular panels;
- Direct spectral tensor-product Gauss-Legendre on far-field panels (`dist >= (1 + near_ratio) * r_patch`);
- Multithreading over target points when `backend.threaded` is enabled.
"""
function _assemble_bie_3d_rows!(V::Matrix{T}, D, A, tgt::SurfaceMesh3D, src::SurfaceMesh3D,
                                i_range::UnitRange{Int}, same_mesh::Bool, need_dlp::Bool, need_adlp::Bool,
                                n_duffy::Int, near_ratio::Float64, q_near::Int,
                                wbary::Vector{Float64}, kfn) where {T}
    p = src.order
    p2 = p * p
    tmp_v = Vector{T}(undef, p2)
    tmp_d = need_dlp ? Vector{T}(undef, p2) : nothing
    tmp_a = need_adlp ? Vector{T}(undef, p2) : nothing
    Lu = Vector{Float64}(undef, p)
    Lv = Vector{Float64}(undef, p)

    @inbounds for i in i_range
        xi = tgt.pts[i]
        nxi = tgt.normals[i]
        for (pidx, patch) in enumerate(src.patches)
            col_start = (pidx - 1) * p2 + 1
            cols = col_start:(pidx * p2)
            r_patch = patch.char_size
            if same_mesh && tgt.patch_of_node[i] == pidx
                uv0 = tgt.local_uv[i]
                duffy_self_panel_weights!(tmp_v, tmp_d, tmp_a, patch, src.gl_nodes,
                                          uv0[1], uv0[2], xi, nxi, kfn;
                                          n_duffy=n_duffy, wbary=wbary, Lu=Lu, Lv=Lv)
                for k in 1:p2
                    V[i, col_start + k - 1] = tmp_v[k]
                    need_dlp && (D[i, col_start + k - 1] = tmp_d[k])
                    need_adlp && (A[i, col_start + k - 1] = tmp_a[k])
                end
            else
                d_center = norm(xi - patch.center)
                if d_center < (1.0 + near_ratio) * r_patch
                    adaptive_near_panel_weights!(tmp_v, tmp_d, tmp_a, patch, src.gl_nodes,
                                                 xi, nxi, kfn; q_ord=q_near, wbary=wbary, Lu=Lu, Lv=Lv)
                    for k in 1:p2
                        V[i, col_start + k - 1] = tmp_v[k]
                        need_dlp && (D[i, col_start + k - 1] = tmp_d[k])
                        need_adlp && (A[i, col_start + k - 1] = tmp_a[k])
                    end
                else
                    for j in cols
                        g, dlp, adlp = kfn(xi, nxi, src.pts[j], src.normals[j])
                        wj = src.weights[j]
                        V[i, j] = g * wj
                        need_dlp && (D[i, j] = dlp * wj)
                        need_adlp && (A[i, j] = adlp * wj)
                    end
                end
            end
        end
    end
    return nothing
end

function assemble_bie_3d(tgt::SurfaceMesh3D, src::SurfaceMesh3D,
                         backend::CPUBackend=CPUBackend();
                         need_dlp::Bool=false, need_adlp::Bool=false,
                         n_duffy::Int=12, near_ratio::Float64=1.5,
                         k_wave::Union{Nothing,ComplexF64}=nothing)
    M, N = length(tgt.pts), length(src.pts)
    T = k_wave === nothing ? Float64 : ComplexF64
    V = zeros(T, M, N)
    D = need_dlp ? zeros(T, M, N) : nothing
    A = need_adlp ? zeros(T, M, N) : nothing

    same_mesh = (tgt === src)
    p = src.order
    q_near = max(p + 4, 10)
    wbary = _barycentric_weights_1d(src.gl_nodes)
    kfn = k_wave === nothing ? kernels_laplace_3d :
          (x, nx, y, ny) -> kernels_helmholtz_3d(x, nx, y, ny, k_wave)

    _get_duffy_01(max(n_duffy, p + 4))
    _get_duffy_01(q_near)

    if backend.threaded && M >= 24 && Threads.nthreads() > 1
        nchunks = min(M, 2 * Threads.nthreads())
        chunk_sz = cld(M, nchunks)
        Threads.@threads for c in 1:nchunks
            i_lo = (c - 1) * chunk_sz + 1
            i_hi = min(c * chunk_sz, M)
            _assemble_bie_3d_rows!(V, D, A, tgt, src, i_lo:i_hi, same_mesh, need_dlp, need_adlp,
                                   n_duffy, near_ratio, q_near, wbary, kfn)
        end
    else
        _assemble_bie_3d_rows!(V, D, A, tgt, src, 1:M, same_mesh, need_dlp, need_adlp,
                               n_duffy, near_ratio, q_near, wbary, kfn)
    end
    return (V=V, D=D, A=A)
end
