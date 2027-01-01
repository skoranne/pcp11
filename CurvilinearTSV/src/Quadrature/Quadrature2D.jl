# Spectral 2D periodic quadrature (Kress / Martensen-Kussmaul log-singularity splitting)
# and cached Fourier-upsampled thin-liner close evaluation (no silent 8x clamp!).

"""
    kress_log_weights(N::Int) -> Vector{Float64}

Exact Martensen-Kussmaul / Kress trigonometric quadrature weights `W_k^(N)` (`k = 0..N-1`) for
    `∫_0^{2π} (-1/(2π) ln(2 |sin((t_i - τ)/2)|)) ψ(τ) dτ ≈ Σ_{j=0}^{N-1} W_{|i-j|}^(N) ψ(τ_j)`
for even `N`, giving exponential (spectral) convergence on smooth closed contours.
"""
function kress_log_weights(N::Int)
    iseven(N) || throw(ArgumentError("Kress quadrature requires even N"))
    W = Vector{Float64}(undef, N)
    halfN = N ÷ 2
    @inbounds for k in 0:N-1
        s = 0.0
        for m in 1:halfN-1
            s += cos(2pi * m * k / N) / m
        end
        W[k+1] = s / N + (iseven(k) ? 1.0 : -1.0) / (N * N)
    end
    return W
end

const _UPSAMPLE_LOCK = ReentrantLock()
const _UPSAMPLE_CACHE = Dict{Tuple{Int,Int},Matrix{Float64}}()

"""
    fourier_upsample_matrix(N::Int, M_factor::Int) -> Matrix{Float64}

Cached trigonometric interpolation matrix mapping `N` equispaced periodic values to `N * M_factor` nodes,
achieving machine-precision close-evaluation across ultra-thin SiO2 liners (`t_ox << R_0`, including sub-50 nm liners).
"""
function fourier_upsample_matrix(N::Int, M_factor::Int)
    M_factor == 1 && return Matrix{Float64}(I, N, N)
    iseven(N) || throw(ArgumentError("N must be even"))
    key = (N, M_factor)
    lock(_UPSAMPLE_LOCK) do
        haskey(_UPSAMPLE_CACHE, key) && return _UPSAMPLE_CACHE[key]
        Nfine = N * M_factor
        P = Matrix{Float64}(undef, Nfine, N)
        halfN = N ÷ 2
        # Notice P[(i+1), (j+1)] depends only on mod(i - M_factor * j, Nfine)! Build 1D kernel of length Nfine in O(N * Nfine):
        kern = Vector{Float64}(undef, Nfine)
        @inbounds for k in 0:(Nfine - 1)
            d = 2pi * k / Nfine
            val = 1.0 + cos(halfN * d)
            for m in 1:(halfN - 1)
                val += 2.0 * cos(m * d)
            end
            kern[k + 1] = val / N
        end
        @inbounds for j in 0:(N - 1)
            jj = M_factor * j
            for i in 0:(Nfine - 1)
                P[i + 1, j + 1] = kern[mod(i - jj, Nfine) + 1]
            end
        end
        _UPSAMPLE_CACHE[key] = P
        return P
    end
end

"""
    close_eval_upsample_factor(target_pts, src::DiscretizedCurve2D; safety=5.0, max_factor=256) -> Int

Determines required Fourier oversampling factor `M` so that fine source spacing `h_fine < d_min / safety`.
Uses an `O(M)` bounding-box lower-bound filter first so well-separated conductors skip the `O(M N)` distance scan,
and allows `max_factor = 256` by default so 20–50 nm thin liners on 5 µm TSVs refine cleanly without clamping.
"""
function close_eval_upsample_factor(target_pts::AbstractVector{SVector{2,Float64}},
                                    src::DiscretizedCurve2D;
                                    safety::Float64=5.0, max_factor::Int=256)
    isempty(target_pts) && return 1
    h_max = maximum(src.weights)
    thresh = safety * h_max
    bmin, bmax = src.bbox_min, src.bbox_max

    # Fast O(M) AABB screening: collect only target points within `thresh` of src's bounding box!
    near_tgts = SVector{2,Float64}[]
    @inbounds for p in target_pts
        dx = max(bmin[1] - p[1], 0.0, p[1] - bmax[1])
        dy = max(bmin[2] - p[2], 0.0, p[2] - bmax[2])
        if dx * dx + dy * dy < thresh * thresh
            push!(near_tgts, p)
        end
    end
    isempty(near_tgts) && return 1

    d2_min = Inf
    @inbounds for p in near_tgts, q in src.pts
        d2 = (p[1] - q[1])^2 + (p[2] - q[2])^2
        if d2 > 1e-28 && d2 < d2_min
            d2_min = d2
        end
    end
    d_min = sqrt(d2_min)
    (!isfinite(d_min) || d_min >= thresh) && return 1
    fac = ceil(Int, thresh / d_min)
    return clamp(fac, 1, max_factor)
end
