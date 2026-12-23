# Validate UnitCircleQuadrature against [S15] Tables 1–4, Ex. 9.2 and [B94] closed forms.
include(joinpath(@__DIR__, "src", "UnitCircleQuadrature.jl"))
using .UnitCircleQuadrature, LinearAlgebra, Printf, CairoMakie

const OK = Ref(true)
function check(name, err, tol)
    pass = err < tol
    OK[] &= pass
    @printf("  [%s] %s: %.2e (tol %.0e)\n", pass ? "PASS" : "FAIL", name, err, tol)
end
trap(N=2^16) = (cis.(2π .* (0:N-1) ./ N), fill(1 / N, N))

# ---------------------------------------------------------------------------
println("1. Table 1: Rogers–Szegő, n = 15, u = 1")
TABLE1 = [  # q => (θ of first node, its weight, weight at θ = π)
    0.1 => (2.020693660378099e-01, 1.053824229964858e-01, 2.767191258819483e-02),
    0.5 => (1.850326604783442e-01, 1.730866443286772e-01, 5.827035590192061e-04),
    0.9 => (1.171019738894465e-01, 2.699653291356543e-01, 3.530250294293521e-12)]

"λ = 1/Σₖ|φₖ(x)|² via the Szegő recurrence ([S15] 2.4, 4.8)."
function christoffel_weight(dd, x)
    φ, φs, s = 1.0 + 0im, 1.0 + 0im, 1.0
    for dk in dd
        e = sqrt(1 - abs2(dk))
        φ, φs = (x * φ + dk * φs) / e, (conj(dk) * x * φ + φs) / e
        s += abs2(φ)
    end
    1 / s
end

for (q, (th1, w1, wpi)) in TABLE1
    n = 15
    d = ComplexF64[(-1)^k * q^(k / 2) for k in 1:n-1]
    local z, w, ipi
    for form in (:hessenberg, :cmv)
        z, w = szego_rule(d, 1.0; form)
        th = angle.(z)
        i1 = argmin(abs.(th .- th1))
        ipi = argmin(abs.(abs.(th) .- π))
        # q = 0.9 table entries carry ~3e-9 round-off; the moment test is the real check
        check(@sprintf("q=%.1f %-10s node + weight rel.err vs table", q, form),
              max(abs(th[i1] - th1), abs(w[i1] - w1) / w1), q < 0.9 ? 1e-12 : 1e-8)
        # exactness: wrapped-Gaussian moments ∫ zᵏ dμ = q^(k²/2), |k| ≤ n-1
        mom = maximum(abs(sum(w .* z .^ k) - q^(k * k / 2)) for k in -(n-1):(n-1))
        check(@sprintf("q=%.1f %-10s exact moments |k|<=14", q, form), mom, 1e-13)
        check(@sprintf("q=%.1f %-10s weight at pi, ABS err", q, form), abs(w[ipi] - wpi), 1e-15)
    end
    cw = christoffel_weight(d, z[ipi])
    check(@sprintf("q=%.1f eigvec weight vs Christoffel 1/sum|phi_k|^2 (rel)", q), abs(w[ipi] - cw) / cw, 1e-9)
    q == 0.9 && @printf("     note: weight at pi = %.12e (eig) / %.12e (Christoffel); table prints %.12e, off by %.1e absolute (round-off in the table)\n",
                        w[ipi], cw, wpi, abs(wpi - cw))
end

# ---------------------------------------------------------------------------
println("2. Tables 2/3/4: rational Szegő, Chebyshev measure (1-cos t)dt/2π, n = 7")
δtab = [6.666666666666666e-01, 5.555555555555556e-01, 2.682926829268292e-01,
        1.844660194174757e-01, 1.433278418451400e-01, 1.184971098265896e-01, 1.017011834319527e-01]
αs = [1 / (k + 1) for k in 1:7]
# Table 3 (v = -1) as printed: two angles appear as π - θ (the node at π as 0,
# and ±2.05495 as ±1.08664).  Corrected version below.
T3_PRINTED = [(0.0, 3.594351732991019e-01), (1.086641439916068, 2.348319150907187e-01),
              (1.169153308542978, 7.385174323898922e-02), (5.136477064591293e-01, 1.159875502074117e-02)]
T3_CORRECTED = [(π, 3.594351732991019e-01), (π - 1.086641439916068, 2.348319150907187e-01),
                (1.169153308542978, 7.385174323898922e-02), (5.136477064591293e-01, 1.159875502074117e-02)]
# Table 4 (v = i) as printed: our rule conjugated, three angles printed as π - θ.
T4_TH = [-9.852343382366260E-01, -8.551217874454911E-01, -3.467594087977110E-01,
         2.602181673212490E-01, 6.297216857300113E-01, 1.319929652919720E+00, 1.339860693483318E+00]
T4_W = [5.111787059177298E-02, 2.792640925331908E-01, 5.837499871365035E-03, 3.533166059075208E-01,
        1.869962102376529E-02, 1.907125846597272E-01, 1.010517254126578E-01]
T4_MIS = in.(T4_TH, Ref([1.319929652919720, -8.551217874454911E-01, 2.602181673212490E-01]))
T4_TH_CORR = [m ? angle(cis(π - t)) : -t for (m, t) in zip(T4_MIS, T4_TH)]

f91(z) = (2 + 7z) / (1 - z / 3) + (1 - z) / (3 - z) + z * (1 + 2z^2) / ((z - 5) * (1 - 6z) * (7 - z))
const EXACT91 = -1.385700268332733
n = 7
for u in (1.0 + 0im, -1.0 + 0im, 1.0im, cis(0.4)), form in (:hessenberg, :cmv)
    M = form === :hessenberg ? szego_hessenberg(δtab[1:n-1], u) : cmv(δtab[1:n-1], u)
    V = mobius_matrix(M, αs)
    uu = round(u; digits=3)
    check("u=$uu $(rpad(form, 10)) Möbius matrix unitary", maximum(abs.(V' * V - I)), 1e-13)
    z, w = rational_szego_rule(δtab[1:n-1], αs, u; form)
    check("u=$uu $(rpad(form, 10)) integral of (9.1), rel.err", abs(apply_rule(f91, z, w) - EXACT91) / abs(EXACT91), 1e-13)
end

let (z, w) = rational_szego_rule(δtab[1:n-1], αs, 1.0)   # survey's v = -1 ↔ our u = +1
    th = angle.(z)
    errs = map(T3_CORRECTED) do (t, wt)
        i = argmin(abs.(abs.(th) .- t))
        max(abs(abs(th[i]) - t), abs(w[i] - wt) / wt)
    end
    check("Table 3 (u=+1, angles corrected) nodes+weights", maximum(errs), 1e-12)
end
for (label, tab) in (("printed", T3_PRINTED), ("corrected", T3_CORRECTED))
    sym = [(t, wt) for (t, wt) in tab if t ∉ (0.0, π)]
    zz = [[cis(t) for (t, _) in tab]; [cis(-t) for (t, _) in sym]]
    ww = [[wt for (_, wt) in tab]; [wt for (_, wt) in sym]]
    @printf("     Table 3 %-9s: rule applied to (9.1) = %+.15f (exact %.15f)\n", label, real(sum(ww .* f91.(zz))), EXACT91)
end

function t4_err(ph)
    z, w = rational_szego_rule(δtab[1:n-1], αs, cis(ph))
    o, oc = sortperm(angle.(z)), sortperm(T4_TH_CORR)
    max(maximum(abs.(angle.(z)[o] .- T4_TH_CORR[oc])), maximum(abs.(w[o] .- T4_W[oc])))
end
"Golden-section minimisation on [a, b]."
function golden(f, a, b; tol=1e-15)
    g = (√5 - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol
        if fc < fd
            b, d, fd = d, c, fc; c = b - g * (b - a); fc = f(c)
        else
            a, c, fc = c, d, fd; d = a + g * (b - a); fd = f(d)
        end
    end
    x = (a + b) / 2
    x, f(x)
end
phfit, errfit = golden(t4_err, -1.34, -1.33)
check(@sprintf("Table 4 (corrected) at fitted u=exp(%.6f i)", phfit), errfit, 1e-8)
@printf("     Table 4 printed: rule applied to (9.1) = %s; corrected: %+.15f (exact %.15f)\n",
        string(round(sum(T4_W .* f91.(cis.(T4_TH))); digits=6)), real(sum(T4_W .* f91.(cis.(T4_TH_CORR)))), EXACT91)
zf, wf = trap()
μ = wf .* (1 .- real.(zf))
check("brute-force check of exact value (9.1)", abs(sum(μ .* f91.(zf)) - EXACT91), 1e-13)

println("   (polynomial Szegő rule, same measure, same f, for contrast)")
# Schur parameters of (1-cos t): δₖ = 1/(k+1)
for n in (7, 14, 28)
    d = [1 / (k + 1) for k in 1:n-1]
    z, w = szego_rule(d, 1.0)
    lp(x) = x^(n - 1) + x^-(n - 1)
    @printf("     n=%2d: Laurent-exactness err %.1e, f(9.1) rel.err %.1e\n", n,
            abs(apply_rule(lp, z, w) - sum(μ .* lp.(zf))), abs(apply_rule(f91, z, w) - EXACT91) / abs(EXACT91))
end

# ---------------------------------------------------------------------------
println("3. Golub–Meurant: Iₙ(exp) = e₁ᵀ exp(H) e₁")
let d = ComplexF64[(-1)^k * 0.5^(k / 2) for k in 1:14]
    z, w = szego_rule(d, 1.0)
    check("e1^T exp(H) e1 vs sum w exp(z)", abs(golub_meurant(exp, szego_hessenberg(d, 1.0)) - apply_rule(exp, z, w)), 1e-13)
end

# ---------------------------------------------------------------------------
println("4. [B94] closed forms for the Poisson measure")
r = 0.6cis(0.7)
for n in (5, 9)
    zc, wc = poisson_polynomial_closed_form(n, r, 1.0)
    z, w = szego_rule(poisson_deltas(n, r), 1.0)
    local zf, wf = trap()
    P = @. (1 - abs2(r)) / abs2(zf - r)
    for k in (-(n - 1), 0, n - 1)
        ex = sum(wf .* P .* zf .^ k)
        check(@sprintf("n=%d k=%+d matrix rule exact", n, k), abs(apply_rule(x -> x^k, z, w) - ex), 1e-12)
        check(@sprintf("n=%d k=%+d closed form (3.8) exact", n, k), abs(apply_rule(x -> x^k, zc, wc) - ex), 1e-12)
    end
    z, w = rational_szego_rule(poisson_deltas(n, r), fill(r, n - 1), 1.0)
    check("n=$n alpha=r: weights all 1/n", maximum(abs.(w .- 1 / n)), 1e-12)
    zc2, _ = poisson_equal_pole_closed_form(n, r, 1.0)
    g(x) = 1 / (x - 1 / conj(r))^2 + 1 / (x - r)          # in L_{-(n-1),n-1}
    ex = sum(wf .* P .* g.(zf))
    check("n=$n alpha=r: rational exactness (matrix)", abs(apply_rule(g, z, w) - ex), 1e-11)
    check("n=$n alpha=r: rational exactness (closed form, 1/n)", abs(sum(g.(zc2)) / n - ex), 1e-11)
end

# ---------------------------------------------------------------------------
println("5. [S15] Ex. 9.2: Poisson weight, f = sin(|R|²), poles at 1/conj(cp)")
r = 0.5 + 0im           # the survey does not print r; any r in D works
cr, ct, cp = 0.8cis(π / 3), 0.8cis(-π / 3), 1.1im
f92(z) = sin(abs((z - cr) * (z - ct) / (z - cp))^2)
zf, wf = trap(2^20)
P = @. (1 - abs2(r)) / abs2(zf - r)
ref = sum(wf .* P .* f92.(zf))
ns = 10:6:400
e_poly = Float64[]; e_rat = Float64[]
for n in ns
    z, w = szego_rule(poisson_deltas(n, r), 1.0)
    push!(e_poly, abs(apply_rule(f92, z, w) - ref) / abs(ref))
    z, w = rational_szego_rule(poisson_deltas(n, r), fill(1 / conj(cp), n - 1), 1.0)
    push!(e_rat, abs(apply_rule(f92, z, w) - ref) / abs(ref))
end
@printf("   n=%d: polynomial rel.err %.1e, rational rel.err %.1e\n", last(ns), e_poly[end], e_rat[end])
check("Ex 9.2 rational reaches <1e-12 by n=400", minimum(e_rat[end-4:end]), 1e-12)

fig = Figure(size=(1000, 420))
ax1 = Axis(fig[1, 1]; yscale=log10, xlabel="n", ylabel="relative error", title="Reproduction of [S15] Fig. 3")
lines!(ax1, collect(ns), e_poly; color=:red, label="Szegő, all αₖ = 0")
lines!(ax1, collect(ns), e_rat; color=:blue, label="rational Szegő, αₖ = 1/c̄ₚ")
axislegend(ax1; position=:rt)
z, _ = rational_szego_rule(poisson_deltas(400, r), fill(1 / conj(cp), 399), 1.0)
ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="[S15] Fig. 4: 400 nodes cluster near z = i")
t = range(0, 2π; length=400)
lines!(ax2, cos.(t), sin.(t); color=:blue, linewidth=0.8)
scatter!(ax2, real.(z), imag.(z); marker=:cross, color=:red, markersize=6)
save(joinpath(@__DIR__, "fig_validation_ex92.png"), fig)

println(OK[] ? "\nALL PASS" : "\nSOME CHECKS FAILED")
