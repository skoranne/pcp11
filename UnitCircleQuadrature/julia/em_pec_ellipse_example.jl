#=
EM example A: quasi-static near field of an elliptical metal (PEC) metalens pillar.

PDE (2D quasi-static limit, cross-section of a nanopillar):
    Δφ = 0              outside the ellipse Ω
    φ = V0              on ∂Ω              (floating conductor)
    φ - φ_inc → 0       at infinity        (zero net induced charge)
    φ_inc(z) = -E0 Re z + (1/2π) Re[p/(z - s)]   uniform field + line dipole at s = tip + d

Joukowski map z = Z(w) = w + c/w (|w| > 1 ↔ exterior of an ellipse with semi-axes
1±c), then ζ = 1/w maps the exterior to D.  Laplace is conformally invariant, so
    φ_sc(z_obs) = ∫_T G dμ_r,   G(ζ) = V0 - φ_inc(Z(1/ζ)),   r = 1/Z⁻¹(z_obs),
with μ_r the Poisson measure (δ₁ = -r, δₖ = 0).

G is rational in ζ with poles 0, 1/w₊, w̄₋ inside D (w± roots of w² - s w + c) and
their reflections outside.  As d → 0, |1/w₊| → 1 and trapezoid/polynomial rules
degrade like |1/w₊|ⁿ.  The rational Szegő rule with α-cycle (0, 1/w₊, w̄₋) is EXACT
with n = 4 nodes for every gap d.
=#
include(joinpath(@__DIR__, "src", "UnitCircleQuadrature.jl"))
using .UnitCircleQuadrature, LinearAlgebra, Printf, CairoMakie

const c, E0, p = 0.4, 1.0, 1.0 + 0im      # semi-axes 1.4 × 0.6, x-directed dipole
const TIP = 1 + c

Zmap(w) = w + c / w
"Exterior branch |w| ≥ 1 of the inverse Joukowski map."
function Zinv(z)
    sq = sqrt(complex(z * z - 4c))
    w1, w2 = (z + sq) / 2, (z - sq) / 2
    abs(w1) ≥ abs(w2) ? w1 : w2
end
φinc(z, s) = -E0 * real(z) + real(p / (z - s)) / 2π

function setup(d)
    s = TIP + d
    disc = sqrt(complex(s^2 - 4c))
    wp, wm = (s + disc) / 2, (s - disc) / 2           # |wp| > 1 > |wm|
    αcyc = ComplexF64[0, 1 / wp, conj(wm)]
    # V0 = mean of φ_inc over T (harmonic measure at ∞ = Poisson at ζ = 0), exact with the rational rule
    z0, w0 = rational_szego_rule(poisson_deltas(4, 0.0), αcyc, 1.0)
    V0 = real(apply_rule(ζ -> φinc(Zmap(1 / ζ), s), z0, w0))
    G(ζ) = V0 - φinc(Zmap(1 / ζ), s)
    s, αcyc, V0, G
end

function reference(G, r; N=2^18)        # midpoint trapezoid, pairwise summation
    ζ = cis.(2π .* ((0:N-1) .+ 0.5) ./ N)
    sum(G.(ζ) .* (1 - abs2(r)) ./ abs2.(ζ .- r)) / N
end

const N_POLY_MAX, N_RAT_MAX = 1000, 200    # dense eig cost; rational rule is exact from n = 4
cycle(a, m) = [a[mod1(i, length(a))] for i in 1:m]

function three_methods(G, r, αcyc, n)
    naive = sum(G(cis(2π * (j + 0.5) / n)) * (1 - abs2(r)) / abs2(cis(2π * (j + 0.5) / n) - r) for j in 0:n-1) / n
    poly = rat = NaN + 0im
    if n ≤ N_POLY_MAX
        z, w = szego_rule(poisson_deltas(n, r), 1.0)
        poly = apply_rule(G, z, w)
    end
    if n ≤ N_RAT_MAX
        z, w = rational_szego_rule(poisson_deltas(n, r), cycle(αcyc, n - 1), 1.0)
        rat = apply_rule(G, z, w)
    end
    naive, poly, rat
end

function main()
    gaps = [0.3, 0.03, 0.003]
    ns = unique(round.(Int, 10 .^ range(log10(3), log10(20000); length=45)))
    fig = Figure(size=(1500, 450))
    println("Example A: PEC ellipse, observation point at the middle of the tip-dipole gap")
    @printf("%7s %13s %9s %18s %7s %9s   rational err @ n=4\n", "gap d", "1-|zeta_obs|", "|1/w+|", "n for 1e-10: trap", "Szegő", "rational")
    for (col, d) in enumerate(gaps)
        s, αcyc, V0, G = setup(d)
        r = 1 / Zinv(TIP + d / 2)
        ref = reference(G, r)
        errs = reduce(vcat, [permutedims([max(abs(m - ref) / abs(ref), 1e-17) for m in three_methods(G, r, αcyc, n)]) for n in ns])
        caps = [ns[end], N_POLY_MAX, N_RAT_MAX]
        need = [(i = findfirst(<(1e-10), errs[:, k]); i === nothing ? ">$(caps[k])" : string(ns[i])) for k in 1:3]
        e4 = abs(three_methods(G, r, αcyc, 4)[3] - ref) / abs(ref)
        @printf("%7.3f %13.2e %9.5f %18s %7s %9s   %.1e\n", d, 1 - abs(r), abs(1 / Zinv(s)), need..., e4)
        ax = Axis(fig[1, col]; xscale=log10, yscale=log10, xlabel="number of nodes n",
                  ylabel=col == 1 ? "relative error in φ_sc(z_obs)" : "",
                  title=@sprintf("gap d = %g:  1-|ζ_obs| = %.1e,  |pole| = %.4f", d, 1 - abs(r), abs(1 / Zinv(s))))
        for (k, (lab, colr)) in enumerate(zip(["trapezoid on g × Poisson kernel", "Szegő, Poisson measure (all α=0)",
                                               "rational Szegő, α-cycle (0, 1/w₊, w̄₋)"], [:red, :magenta, :blue]))
            keep = .!isnan.(errs[:, k])
            scatterlines!(ax, ns[keep], errs[keep, k]; color=colr, markersize=k == 3 ? 6 : 0, label=lab)
        end
        col == 1 && axislegend(ax; position=:lb, labelsize=10)
    end
    Label(fig[0, :], "Exterior Dirichlet problem for a floating PEC elliptical pillar + line dipole at gap d")
    save(joinpath(@__DIR__, "fig_A_convergence.png"), fig)

    # physics + conditioning check: φ_total → V0 as z_obs → ∂Ω
    d = 0.03
    s, αcyc, V0, G = setup(d)
    @printf("boundary check (d=%g, V0=%.6f): max |phi_total - V0| at 7 points a distance eps outside dOmega\n", d, V0)
    for ε in (1e-2, 1e-4, 1e-6, 1e-8)
        zb = Zmap.(cis.(range(0.01, 2π; length=7)) .* (1 + ε))
        dev = maximum(zb) do zo
            r = 1 / Zinv(zo)
            z, w = rational_szego_rule(poisson_deltas(4, r), αcyc, 1.0)
            abs(φinc(zo, s) + real(apply_rule(G, z, w)) - V0)
        end
        @printf("   eps=%.0e:  %.1e   (dev/eps = %.1f: the physical normal field, i.e. O(eps) as it must be)\n", ε, dev, dev / ε)
    end

    # where the nodes go (n = 24)
    n = 24
    r = 1 / Zinv(TIP + d / 2)
    tt = range(0, 2π; length=400)
    fig = Figure(size=(1200, 430))
    ax1 = Axis(fig[1, 1]; aspect=DataAspect(), title="nodes on the pillar boundary, n=$n, gap d=$d")
    ax2 = Axis(fig[1, 2]; yscale=log10, xlabel="boundary parameter arg w  (w = e^{ix}, z = w + c/w)",
               ylabel="weight", title="weights vs boundary position")
    lines!(ax1, real.(Zmap.(cis.(tt))), imag.(Zmap.(cis.(tt))); color=:black)
    for (lab, mk, (z, w)) in [("Szegő, Poisson measure (α=0)", :circle, szego_rule(poisson_deltas(n, r), 1.0)),
                              ("rational Szegő, α-cycle", :rect, rational_szego_rule(poisson_deltas(n, r), cycle(αcyc, n - 1), 1.0))]
        zz = Zmap.(1 ./ z)
        scatter!(ax1, real.(zz), imag.(zz); marker=mk, color=:transparent, strokewidth=1, strokecolor=mk === :circle ? :red : :blue, label=lab)
        scatter!(ax2, angle.(1 ./ z), w; marker=mk, color=:transparent, strokewidth=1, strokecolor=mk === :circle ? :red : :blue, label=lab)
    end
    scatter!(ax1, [real(s)], [0.0]; marker=:star5, markersize=16, color=:blue, label="dipole")
    scatter!(ax1, [TIP + d / 2], [0.0]; marker=:xcross, markersize=12, color=:green, label="z_obs")
    vlines!(ax2, [0.0]; color=:blue, linestyle=:dot, label="tip (facing the dipole)")
    axislegend(ax1; position=:lb, labelsize=9); axislegend(ax2; labelsize=9)
    save(joinpath(@__DIR__, "fig_A_nodes.png"), fig)

    # potential and |E| map: one 4-node rational Szegő rule per grid point
    d = 0.1
    s, αcyc, V0, G = setup(d)
    xs = range(-2.6, 2.6; length=521); ys = range(-1.6, 1.6; length=321)
    φ = fill(V0, length(xs), length(ys)); outside = fill(false, length(xs), length(ys))   # Array{Bool}: BitArray writes race across threads
    Threads.@threads for ix in eachindex(xs)
        for iy in eachindex(ys)
            zg = complex(xs[ix], ys[iy])
            wg = Zinv(zg)
            abs(wg) > 1 + 1e-6 || continue
            outside[ix, iy] = true
            z, w = rational_szego_rule(poisson_deltas(4, 1 / wg), αcyc, 1.0)
            φ[ix, iy] = φinc(zg, s) + real(apply_rule(G, z, w))
        end
    end
    # central-difference gradient (one-sided at the edges), like numpy.gradient
    function grad(f, h, dim)
        g = similar(f); m = size(f, dim)
        for i in 1:m
            lo, hi = max(i - 1, 1), min(i + 1, m)
            g[ntuple(k -> k == dim ? i : Colon(), 2)...] =
                (selectdim(f, dim, hi) .- selectdim(f, dim, lo)) ./ ((hi - lo) * h)
        end
        g
    end
    Emag = hypot.(grad(φ, step(xs), 1), grad(φ, step(ys), 2))
    Emag[.!outside] .= NaN
    near = [abs(complex(x, y) - s) < 0.08 for x in xs, y in ys]
    fig = Figure(size=(1400, 380))
    ax1 = Axis(fig[1, 1]; aspect=DataAspect(), title="potential φ (PEC pillar, uniform field + dipole at gap d=$d)")
    contour!(ax1, xs, ys, ifelse.(near, NaN, φ); levels=60, colormap=:RdBu)
    ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="|E| (field enhancement → χ(3) hot spot)")
    hm = heatmap!(ax2, xs, ys, log10.(ifelse.(near, NaN, Emag) ./ E0); colormap=:inferno, colorrange=(-1, 1.5), nan_color=:gray80)
    Colorbar(fig[1, 3], hm; label="log10 |E|/E0")
    lines!(ax1, real.(Zmap.(cis.(tt))), imag.(Zmap.(cis.(tt))); color=:black)
    lines!(ax2, real.(Zmap.(cis.(tt))), imag.(Zmap.(cis.(tt))); color=:white)
    save(joinpath(@__DIR__, "fig_A_field_map.png"), fig)
    println("field map: $(count(outside)) points, each a 4-node rational Szegő rule (4×4 eigenproblems, $(Threads.nthreads()) threads)")
end

main()
