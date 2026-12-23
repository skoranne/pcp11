#=
EM example B: harmonic content of a saturable nonlinearity (harmonic balance /
nonlinear-metalens post-processing).

    P(t) = χ E(t) / (1 + E(t)²/Es²),   E(t) = A cos θ,  θ = ωt.

Harmonic balance needs cₖ = (1/2π)∫ P(θ) e^{-ikθ} dθ = ∫_T P(z) z^{-k} dλ(z), an
integral on T against Lebesgue measure (all δₖ = 0).  With z = e^{iθ},
E = (A/2)(z + 1/z) and P is rational in z with poles ±ia (inside), ±i/a (outside),
a = √(1+β²) - β, β = Es/A.  Deep saturation (A ≫ Es) pushes a → 1 and the FFT
(= polynomial Szegő rule for Lebesgue) needs M ~ ln ε / ln a samples.  The
rational Szegő rule with α = (0 × k, ia, -ia) has P z^{-k} in its exactness space
for n = k + 3 nodes: exact, for every A/Es.
=#
include(joinpath(@__DIR__, "src", "UnitCircleQuadrature.jl"))
using .UnitCircleQuadrature, Printf, CairoMakie

const χ, Es = 1.0, 1.0
P_of_z(z, A) = (E = A * (z + 1 / z) / 2; χ * E / (1 + (E / Es)^2))

"cₖ by an M-point trapezoid/DFT; returns c[k+1] = cₖ for k = 0…kmax."
function dft_coeffs(A, M, kmax)
    c = zeros(ComplexF64, kmax + 1)
    for j in 0:M-1
        θ = 2π * j / M
        E = A * cos(θ)
        Pj = χ * E / (1 + (E / Es)^2)
        for k in 0:kmax
            c[k+1] += Pj * cis(-k * θ)
        end
    end
    c ./ M
end

function rational_coeff(A, k)
    β = Es / A
    a = sqrt(1 + β^2) - β
    α = ComplexF64[zeros(k); im * a; -im * a]
    n = length(α) + 1                       # n = k + 3
    z, w = rational_szego_rule(lebesgue_deltas(n), α, 1.0)
    apply_rule(x -> P_of_z(x, A) * x^(-k), z, w), n
end

function main()
    ratios = [1.0, 10.0, 100.0, 1000.0]
    harmonics = [1, 3, 5, 7]
    REF_M = 2^21
    Ms = 2 .^ (3:17)
    KMAX = 39
    println("Example B: Fourier coefficients of P = chi E/(1+E^2/Es^2), E = A cos(theta)")
    @printf("%7s %10s %3s %22s %21s %16s\n", "A/Es", "pole |ia|", "k", "c_k (reference)", "rational err (n=k+3)", "FFT M for 1e-12")
    fig = Figure(size=(1200, 450))
    ax1 = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="FFT samples M", ylabel="error in c₃ (relative to |c₁|)",
               title="3rd-harmonic coefficient of a saturable nonlinearity")
    ax2 = Axis(fig[1, 2]; yscale=log10, xlabel="harmonic k", ylabel="|cₖ| / |c₁|", title="harmonic spectrum (slow decay = poles near T)")
    for A in ratios
        ref = dft_coeffs(A, REF_M, KMAX)
        a = sqrt(1 + (Es / A)^2) - Es / A
        fft_err = Dict(k => Float64[] for k in harmonics)
        for M in Ms
            cm = dft_coeffs(A, M, 7)
            for k in harmonics
                push!(fft_err[k], abs(cm[k+1] - ref[k+1]) / abs(ref[2]))
            end
        end
        for k in harmonics
            ck, n = rational_coeff(A, k)
            i = findfirst(<(1e-12), fft_err[k])
            @printf("%7.0f %10.6f %3d %+22.15e %21.1e %16s\n", A, a, k, real(ref[k+1]),
                    abs(ck - ref[k+1]) / abs(ref[2]), i === nothing ? ">$(Ms[end])" : string(Ms[i]))
        end
        scatterlines!(ax1, Ms, max.(fft_err[3], 1e-17); markersize=5, label="FFT, A/Es=$(Int(A))")
        kk = 1:2:KMAX
        scatterlines!(ax2, collect(kk), abs.(ref[kk.+1]) ./ abs(ref[2]); markersize=5, label="A/Es=$(Int(A))")
    end
    hlines!(ax1, [1e-16]; color=:blue, linestyle=:dash, label="rational Szegő, n = 6 nodes (all A/Es)")
    axislegend(ax1; labelsize=10); axislegend(ax2; labelsize=10, position=:rt)
    save(joinpath(@__DIR__, "fig_B_harmonics.png"), fig)
end

main()
