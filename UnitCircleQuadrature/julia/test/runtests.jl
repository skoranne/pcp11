using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "UnitCircleQuadrature.jl"))
using .UnitCircleQuadrature

@testset "UnitCircleQuadrature regressions" begin
    @testset "Lebesgue n=8 (Wolfram-exact: dθ/2π, moments 0 for k!=0 mod n)" begin
        n = 8
        z, w = szego_rule(lebesgue_deltas(n), 1.0)
        @test length(z) == n
        @test maximum(abs.(abs.(z) .- 1)) < 1e-14
        @test isapprox(sum(w), 1.0; atol=1e-14)
        @test all(isreal, w)
        @test maximum(abs, w .- 1 / n) < 1e-14
        # Wolfram/analytic: (1/2π)∫ z^k dθ = 0 for k!=0
        for k in ( -7, -3, -2, -1, 1, 2, 3, 7 )
            @test abs(sum(w .* z .^ k)) < 1e-14
        end
        @test abs(sum(w .* z .^ 0) - 1.0) < 1e-14
    end

    @testset "Poisson r=0.6 n=5 polynomial B94 (vs Wolfram reference)" begin
        # WolframLanguageEvaluator reference (computed via Solve + B94 weight formula):
        # r=6/10; eq=(z-r)z^(n-1)+wpar*(1-Conjugate[r]*z); roots/wts below.
        r = 0.6
        n = 5
        wolfram_roots = ComplexF64[
            -0.10990195135927848 - 0.9939424334876858im,
             0.9099019513592785  - 0.4148233827939033im,
            -1.0 + 0.0im,
            -0.10990195135927848 + 0.9939424334876858im,
             0.9099019513592785  + 0.4148233827939033im,
        ]
        wolfram_w = [
            0.09685919872598774,
            0.3737290365681299,
            0.058823529411764705,
            0.09685919872598774,
            0.3737290365681299,
        ]
        # sort both by angle for comparison
        pw = sortperm(angle.(wolfram_roots))
        wolfram_roots = wolfram_roots[pw]; wolfram_w = wolfram_w[pw]

        zc, wc = poisson_polynomial_closed_form(n, r, 1.0)
        @test isapprox(sum(wc), 1.0; atol=1e-14)
        @test maximum(abs.(abs.(zc) .- 1)) < 1e-12
        # node/weight match vs Wolfram
        @test maximum(abs.(zc .- wolfram_roots)) < 1e-12
        @test maximum(abs.(wc .- wolfram_w)) < 1e-12
        # exact moments vs Wolfram/analytic: I(z^k)=r^|k|
        for k in -(n - 1):(n - 1)
            @test abs(sum(wc .* zc .^ k) - r^abs(k)) < 1e-12
        end

        # matrix Szegő rule gives same moments
        z, w = szego_rule(poisson_deltas(n, r), 1.0)
        for k in -(n - 1):(n - 1)
            @test abs(sum(w .* z .^ k) - r^abs(k)) < 1e-12
        end
    end

    @testset "Rogers-Szegő q=0.5 n=15 (vs Mathematica/paper table [S15] Table 1)" begin
        q = 0.5; n = 15
        δ = ComplexF64[(-1)^k * q^(k / 2) for k in 1:n-1]
        # paper/Mathematica reference values (Table 1, q=0.5)
        th1_ref = 1.850326604783442e-01
        w1_ref  = 1.730866443286772e-01
        wpi_ref = 5.827035590192061e-04
        for form in (:hessenberg, :cmv)
            z, w = szego_rule(δ, 1.0; form=form)
            th = angle.(z)
            i1 = argmin(abs.(th .- th1_ref))
            ipi = argmin(abs.(abs.(th) .- π))
            @test abs(th[i1] - th1_ref) < 1e-12
            @test abs(w[i1] - w1_ref) / w1_ref < 1e-12
            @test abs(w[ipi] - wpi_ref) < 1e-15  # absolute (value is ~5.8e-4)
            # wrapped-Gaussian moments: q^(k^2/2)
            mom = maximum(abs(sum(w .* z .^ k) - q^(k * k / 2)) for k in -(n - 1):(n - 1))
            @test mom < 1e-13
        end
    end

    @testset "Poisson rational/equal-pole closed forms [B94]" begin
        r = 0.6cis(0.7)
        for n in (5, 9)
            z, w = rational_szego_rule(poisson_deltas(n, r), fill(r, n - 1), 1.0)
            @test maximum(abs.(w .- 1 / n)) < 1e-12
            zc, _ = poisson_equal_pole_closed_form(n, r, 1.0)
            # trapezoidal reference on Lebesgue
            zf = cis.(2π .* (0:2^16-1) ./ 2^16); wf = fill(1 / 2^16, 2^16)
            P = @. (1 - abs2(r)) / abs2(zf - r)
            g(x) = 1 / (x - 1 / conj(r))^2 + 1 / (x - r)
            ex = sum(wf .* P .* g.(zf))
            @test abs(apply_rule(g, z, w) - ex) < 1e-10
            @test abs(sum(g.(zc)) / n - ex) < 1e-10
        end
    end

    @testset "CMV and Hessenberg agree" begin
        q = 0.5; n = 12
        δ = ComplexF64[(-1)^k * q^(k / 2) for k in 1:n-1]
        zh, wh = szego_rule(δ, 1.0; form=:hessenberg)
        zc, wc = szego_rule(δ, 1.0; form=:cmv)
        @test maximum(abs.(zh .- zc)) < 1e-12
        @test maximum(abs.(wh .- wc)) < 1e-12
    end
end
