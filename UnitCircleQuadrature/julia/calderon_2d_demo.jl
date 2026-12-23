#=
Calderón preconditioning in 2D, on the same elliptical pillar as Example A.

For a z-invariant scatterer Maxwell splits into two scalar problems:
  TM (E = E_z ẑ):  EFIE = single layer       V φ = -E_inc          (operator order -1)
  TE (H = H_z ẑ):  EFIE = hypersingular      W ψ = ...             (operator order +1)
with V φ(x) = ∫ Φ(x,y) φ(y) ds_y, Φ = (i/4) H₀⁽¹⁾(k|x-y|), W = -∂ₙ D (Maue form below).
Calderón identities (any k, smooth closed Γ):
      W V = I/4 - K'²,     V W = I/4 - K²
so the TE operator preconditions the TM one and vice versa: an order -1 times an
order +1 operator is identity/4 plus compact.  This is the 2D shadow of the 3D
identity T² = -I/4 + K² for the EFIE operator T, which is what [Christiansen–
Nédélec 2002] and [Andriulli et al. 2008] discretise with Buffa–Christiansen
dual elements.

Discretisation: Nyström on the 2π-periodic parametrisation, with Kress's
log-split product quadrature (Kress 1995; Colton–Kress, Inverse Acoustic and EM
Scattering, §3.6), i.e. the trapezoid rule on T plus log-weights — the Lebesgue
Szegő rule of the quadrature library with a singularity correction.
=#
using LinearAlgebra, SpecialFunctions, Printf, CairoMakie

const EULER = Base.MathConstants.eulergamma

struct Curve
    t::Vector{Float64}; x::Matrix{Float64}; nrm::Matrix{Float64}; sp::Vector{Float64}; curvterm::Vector{Float64}
end
"Ellipse with semi-axes a1, a2 on N equispaced parameter points (N odd recommended)."
function ellipse(a1, a2, N)
    t = 2π .* (0:N-1) ./ N
    x = [a1 .* cos.(t) a2 .* sin.(t)]
    dx = [-a1 .* sin.(t) a2 .* cos.(t)]
    sp = hypot.(dx[:, 1], dx[:, 2])
    nrm = [dx[:, 2] -dx[:, 1]] ./ sp                      # outward for counter-clockwise
    ddx = -x
    curvterm = vec(sum(nrm .* ddx; dims=2)) ./ sp          # n·x''/|x'|
    Curve(collect(t), x, nrm, sp, curvterm)
end

"""Kress log weights R_|i-j| for ∫₀^{2π} ln(4 sin²((t-τ)/2)) f(τ) dτ on N equispaced points
(exact for trigonometric interpolants; the even-N version carries the Nyquist term)."""
function kress_R(N)
    M = (N - 1) ÷ 2
    [-(4π / N) * sum(cos(2π * m * d / N) / m for m in 1:M; init=0.0) -
     (iseven(N) ? (4π / N^2) * cos(π * d) : 0.0) for d in 0:N-1]
end

"Single layer V and adjoint double layer K' (normal at the target)."
function V_Kp(C::Curve, k)
    N = length(C.t); h = 2π / N; R = kress_R(N)
    V = zeros(ComplexF64, N, N); Kp = zeros(ComplexF64, N, N)
    for j in 1:N, i in 1:N
        Rij = R[abs(i - j)+1]
        if i == j
            M1 = -C.sp[j] / 4π
            M2 = (im / 4 - EULER / 2π - log(k * C.sp[i] / 2) / 2π) * C.sp[i]
            V[i, i] = Rij * M1 + h * M2
            Kp[i, i] = h * C.curvterm[i] / 4π
        else
            dx = C.x[i, 1] - C.x[j, 1]; dy = C.x[i, 2] - C.x[j, 2]
            r = hypot(dx, dy); lg = log(4 * sin((C.t[i] - C.t[j]) / 2)^2)
            M = (im / 4) * hankelh1(0, k * r) * C.sp[j]
            M1 = -besselj0(k * r) * C.sp[j] / 4π
            V[i, j] = Rij * M1 + h * (M - M1 * lg)
            ndot = (C.nrm[i, 1] * dx + C.nrm[i, 2] * dy) / r
            L = -(im * k / 4) * hankelh1(1, k * r) * ndot * C.sp[j]
            L1 = (k / 4π) * besselj1(k * r) * ndot * C.sp[j]
            Kp[i, j] = Rij * L1 + h * (L - L1 * lg)
        end
    end
    V, Kp
end

"""Fourier differentiation matrix d/dt on N equispaced points of [0, 2π).
Even N: the Nyquist mode cos(Nt/2) is mapped to 0, which gives the discrete W a
spurious near-null vector (see part 1).  Odd N has no Nyquist mode."""
fourierD(N) = [i == j ? 0.0 : 0.5 * (-1)^(i - j) * (iseven(N) ? cot(π * (i - j) / N) : csc(π * (i - j) / N))
               for i in 1:N, j in 1:N]

"Hypersingular operator by Maue's formula: W = -∂ₛ V ∂ₛ - k² (n·V n)."
function hypersingular(C::Curve, V, k)
    Ds = Diagonal(1 ./ C.sp) * fourierD(length(C.t))
    -Ds * V * Ds - k^2 * (Diagonal(C.nrm[:, 1]) * V * Diagonal(C.nrm[:, 1]) + Diagonal(C.nrm[:, 2]) * V * Diagonal(C.nrm[:, 2]))
end

"Unrestarted GMRES (Arnoldi + Givens); returns iterations to reach rel. residual tol."
function gmres_iters(A, b; tol=1e-10, maxit=size(A, 1))
    N = length(b); β = norm(b)
    Q = zeros(ComplexF64, N, maxit + 1); H = zeros(ComplexF64, maxit + 1, maxit)
    cs = zeros(ComplexF64, maxit); sn = zeros(ComplexF64, maxit); g = zeros(ComplexF64, maxit + 1)
    Q[:, 1] = b / β; g[1] = β
    for j in 1:maxit
        v = A * Q[:, j]
        for i in 1:j
            H[i, j] = dot(Q[:, i], v); v -= H[i, j] * Q[:, i]
        end
        H[j+1, j] = norm(v); Q[:, j+1] = v / H[j+1, j]
        for i in 1:j-1
            h1, h2 = H[i, j], H[i+1, j]
            H[i, j] = conj(cs[i]) * h1 + conj(sn[i]) * h2
            H[i+1, j] = -sn[i] * h1 + cs[i] * h2
        end
        ρ = hypot(abs(H[j, j]), abs(H[j+1, j]))
        cs[j] = H[j, j] / ρ; sn[j] = H[j+1, j] / ρ
        H[j, j] = ρ; H[j+1, j] = 0
        g[j+1] = -sn[j] * g[j]; g[j] = conj(cs[j]) * g[j]
        abs(g[j+1]) / β < tol && return j
    end
    maxit
end

const OK = Ref(true)
check(name, err, tol) = (OK[] &= err < tol; @printf("  [%s] %s: %.2e (tol %.0e)\n", err < tol ? "PASS" : "FAIL", name, err, tol))

function main()
    a1, a2 = 1.4, 0.6

    println("0. Operator checks")
    # circle of radius a: Fourier modes are eigenvectors with known eigenvalues
    a, k, N = 1.0, 2.0, 65
    C = ellipse(a, a, N); V, Kp = V_Kp(C, k); W = hypersingular(C, V, k)
    x = k * a
    J(m) = besselj(m, x); Hm(m) = hankelh1(m, x)
    Jd(m) = (besselj(m - 1, x) - besselj(m + 1, x)) / 2; Hd(m) = (hankelh1(m - 1, x) - hankelh1(m + 1, x)) / 2
    errV = errW = errK = 0.0
    for m in 0:20
        e = cis.(m .* C.t)
        λV = im * π * a / 2 * J(m) * Hm(m)
        λW = -im * π * k^2 * a / 2 * Jd(m) * Hd(m)
        λK = im * π * k * a / 4 * (Jd(m) * Hm(m) + J(m) * Hd(m))
        errV = max(errV, norm(V * e - λV * e) / norm(e) / abs(λV))
        errW = max(errW, norm(W * e - λW * e) / norm(e) / max(abs(λW), 1))
        errK = max(errK, norm(Kp * e - λK * e) / norm(e))
    end
    check("circle: V on modes |m|<=20 vs (iπa/2) J_m H_m (rel)", errV, 1e-10)
    check("circle: W on modes |m|<=20 vs -(iπk²a/2) J_m' H_m'", errW, 1e-9)
    check("circle: K' on modes |m|<=20 vs (iπka/4)(J_m H_m)'", errK, 1e-10)
    # Calderón identity on the ellipse, checked on smooth densities (spectral convergence)
    for N in (65, 129, 257)
        C = ellipse(a1, a2, N); V, Kp = V_Kp(C, 2.0); W = hypersingular(C, V, 2.0)
        f = exp.(cos.(C.t) .+ 0.5im .* sin.(2 .* C.t))
        res = norm(W * (V * f) - (f / 4 - Kp * (Kp * f))) / norm(f)
        check("ellipse N=$N: ‖WVf - (f/4 - K'²f)‖/‖f‖", res, N == 65 ? 1e-6 : 1e-10)
    end

    # ---------------------------------------------------------------- 1. h-refinement
    println("\n1. Dense-discretisation breakdown (k = 2, plane wave, TM sound-soft: V φ = -u_inc)")
    k = 2.0
    @printf("%6s %10s %10s %10s %12s %12s %20s\n", "N", "cond(V)", "cond(W)", "cond(WV)", "GMRES(V)", "GMRES(WV)", "cond(WV), N-1 even")
    Ns = [33, 65, 129, 257, 513, 1025]
    cV = Float64[]; cW = Float64[]; cWV = Float64[]; itV = Int[]; itWV = Int[]; cWVeven = Float64[]
    for N in Ns
        Ce = ellipse(a1, a2, N - 1); Ve, _ = V_Kp(Ce, k)
        push!(cWVeven, cond(hypersingular(Ce, Ve, k) * Ve))
        C = ellipse(a1, a2, N); V, _ = V_Kp(C, k); W = hypersingular(C, V, k)
        b = -cis.(k .* (C.x[:, 1] .* cos(0.3) .+ C.x[:, 2] .* sin(0.3)))
        push!(cV, cond(V)); push!(cW, cond(W)); push!(cWV, cond(W * V))
        push!(itV, gmres_iters(V, b)); push!(itWV, gmres_iters(W * V, W * b))
        @printf("%6d %10.1f %10.1f %10.2f %12d %12d %20.1f\n", N, cV[end], cW[end], cWV[end], itV[end], itWV[end], cWVeven[end])
    end

    # ---------------------------------------------------------------- 2. low frequency
    println("\n2. Low-frequency behaviour (N = 257)")
    ks = 10.0 .^ (0:-1:-6)
    @printf("%8s %10s %10s %10s %14s\n", "k", "cond(V)", "cond(W)", "cond(WV)", "σmin(WV)")
    lV = Float64[]; lW = Float64[]; lWV = Float64[]
    for kval in ks
        Ck = ellipse(a1, a2, 257); Vk, _ = V_Kp(Ck, kval); Wk = hypersingular(Ck, Vk, kval)
        s = svdvals(Wk * Vk)
        push!(lV, cond(Vk)); push!(lW, cond(Wk)); push!(lWV, s[1] / s[end])
        @printf("%8.0e %10.2e %10.2e %10.2e %14.2e\n", kval, lV[end], lW[end], lWV[end], s[end])
    end

    # ---------------------------------------------------------------- 3. resonances
    println("\n3. Interior resonances: σmin vs k (N = 129)")
    kk = range(0.5, 8.0; length=300)
    sV = Float64[]; sW = Float64[]; sWV = Float64[]; sC = Float64[]
    for kval in kk
        Cr = ellipse(a1, a2, 129); Vr, Kpr = V_Kp(Cr, kval); Wr = hypersingular(Cr, Vr, kval)
        push!(sV, svdvals(Vr)[end]); push!(sW, svdvals(Wr)[end] / kval); push!(sWV, svdvals(Wr * Vr)[end])
        push!(sC, svdvals(I / 2 + Kpr - im * kval * Vr)[end])     # direct Burton–Miller-type CFIE (TM)
    end
    dips = [kk[i] for i in 2:length(kk)-1 if sWV[i] < sWV[i-1] && sWV[i] < sWV[i+1] && sWV[i] < 1e-2]
    println("   σmin(WV) dips (< 1e-2) at k ≈ ", join([@sprintf("%.3f", d) for d in dips], ", "))
    @printf("   min over k of σmin: V %.1e, W/k %.1e, WV %.1e, CFIE (1/2+K'-ikV) %.2e\n", minimum(sV), minimum(sW), minimum(sWV), minimum(sC))

    # ---------------------------------------------------------------- figure
    fig = Figure(size=(1500, 450))
    ax1 = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="N (points on Γ)", ylabel="condition number",
               title="h-refinement, k = 2")
    scatterlines!(ax1, Ns, cV; label="TM-EFIE V"); scatterlines!(ax1, Ns, cW; label="TE-EFIE W")
    scatterlines!(ax1, Ns, cWV; label="Calderón W·V (odd N)")
    scatterlines!(ax1, Ns .- 1, cWVeven; label="W·V, even N (Nyquist artefact)", linestyle=:dash)
    axislegend(ax1; position=:lt)
    ax2 = Axis(fig[1, 2]; xscale=log10, yscale=log10, xlabel="k", ylabel="condition number",
               title="low frequency, N = 257", xreversed=true)
    scatterlines!(ax2, ks, lV; label="V"); scatterlines!(ax2, ks, lW; label="W"); scatterlines!(ax2, ks, lWV; label="W·V")
    axislegend(ax2; position=:lt)
    ax3 = Axis(fig[1, 3]; yscale=log10, xlabel="k", ylabel="smallest singular value", title="interior resonances, N = 129")
    lines!(ax3, kk, sV; label="V"); lines!(ax3, kk, sW; label="W / k"); lines!(ax3, kk, sWV; label="W·V")
    lines!(ax3, kk, sC; label="CFIE ½+K'−ikV", linewidth=2)
    axislegend(ax3; position=:rb)
    save(joinpath(@__DIR__, "fig_calderon_2d.png"), fig)
    println(OK[] ? "\nALL CHECKS PASS" : "\nSOME CHECKS FAILED")
end

main()
