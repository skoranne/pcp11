# High-frequency inductance extraction for curvilinear vias and bumps.
#
# Two complementary models:
#  (1) 2D, skin-effect limit. Current flows on conductor surfaces so that each surface is a
#      line of constant A_z. This is the same boundary value problem as electrostatics, hence
#          L' = μ0 ε0 C0'^{-1}
#      with C0' the vacuum capacitance matrix referred to the return conductors. Proximity
#      effect is included exactly; end effects are not.
#  (2) Partial inductances of finite straight conductors of length h (filament formula),
#      with the equivalent high-frequency radius of a non-circular cross-section given by
#      its logarithmic capacity. End effects are included; proximity effect is not.

const MU0 = 4pi * 1e-7
const EPS0 = 8.8541878128e-12

"""
    logarithmic_capacity(curve; N=64) -> Float64

Logarithmic capacity (exterior conformal radius) of a closed contour: the radius of the
circle that carries the same high-frequency external inductance and the same far field.
Equals R for a circle and (a+b)/2 for an ellipse.
"""
function logarithmic_capacity(curve::AbstractCurve2D; N::Int=64, backend::AbstractBackend=CPUBackend())
    dc = discretize(curve, N)
    A = zeros(Float64, N + 1, N + 1)
    A[1:N, 1:N] = assemble_slp_2d(dc, dc, backend; self_curve=true)
    A[1:N, N + 1] .= 1.0
    A[N + 1, 1:N] .= dc.weights
    rhs = zeros(Float64, N + 1)
    rhs[N + 1] = 1.0                      # unit total charge, zero potential on the contour
    sol = A \ rhs
    return exp(2pi * sol[N + 1])          # u ~ -(1/2π) ln(|x|/cap) at infinity
end

"""
    hf_inductance_2d(curves, ground; N=32) -> (L, sig)

Per-unit-length loop inductance matrix [H/m] of the conductors not listed in `ground`, in the
skin-effect limit, with the `ground` conductors (indices into `curves`) carrying the return
current. `sig` lists the signal indices in the order of the rows of `L`.
"""
function hf_inductance_2d(curves::AbstractVector{<:AbstractCurve2D}, ground::AbstractVector{Int};
                          N::Int=32, backend::AbstractBackend=CPUBackend())
    isempty(ground) && throw(ArgumentError("at least one return conductor is required"))
    sig = setdiff(1:length(curves), ground)
    C0 = solve_capacitance_2d_exterior(curves, EPS0; N=N, backend=backend)
    Css = Symmetric(0.5 * (C0[sig, sig] + C0[sig, sig]'))
    return (L=MU0 * EPS0 * inv(Css), sig=sig)
end

"""
    partial_mutual_inductance(h, d) -> Float64

Mutual partial inductance [H] of two parallel filaments of length `h` at distance `d`.
"""
function partial_mutual_inductance(h::Real, d::Real)
    u = h / d
    return MU0 * h / (2pi) * (log(u + sqrt(1 + u^2)) - sqrt(1 + 1 / u^2) + 1 / u)
end

"""
    partial_self_inductance(h, r_eq) -> Float64

High-frequency self partial inductance [H] of a straight conductor of length `h` whose
cross-section has logarithmic capacity `r_eq` (surface current; no internal inductance).
"""
partial_self_inductance(h::Real, r_eq::Real) = partial_mutual_inductance(h, r_eq)

"""
    partial_inductance_matrix(centers, r_eq, h) -> Matrix

Partial inductance matrix [H] of parallel conductors of length `h` at 2D positions `centers`
with equivalent radii `r_eq` (scalar or vector).
"""
function partial_inductance_matrix(centers::AbstractVector, r_eq, h::Real)
    n = length(centers)
    Lp = zeros(Float64, n, n)
    for i in 1:n
        Lp[i, i] = partial_self_inductance(h, r_eq isa Number ? r_eq : r_eq[i])
        for j in i+1:n
            d = hypot(centers[i][1] - centers[j][1], centers[i][2] - centers[j][2])
            Lp[i, j] = Lp[j, i] = partial_mutual_inductance(h, d)
        end
    end
    return Lp
end

"""
    loop_inductance(Lp, sig, gnd) -> Matrix

Loop inductance matrix of the `sig` conductors when the `gnd` conductors are connected in
parallel at both ends and carry the total return current.
"""
function loop_inductance(Lp::AbstractMatrix, sig::AbstractVector{Int}, gnd::AbstractVector{Int})
    Lss, Lsg, Lgs, Lgg = Lp[sig, sig], Lp[sig, gnd], Lp[gnd, sig], Lp[gnd, gnd]
    one_g = ones(length(gnd))
    X = Lgg \ Lgs                         # ng × ns
    y = Lgg \ one_g                       # ng
    # common drop v across the return conductors per unit signal current (row vector)
    v = (one_g' * X .- ones(1, length(sig))) ./ (one_g' * y)
    dIg = y * v .- X                      # return-current distribution, columns sum to -1
    L = Lss .+ Lsg * dIg .- ones(length(sig)) * v
    return 0.5 * (L + L')
end
