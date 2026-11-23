using TestItems
using Test
using CurvilinearTSV
using CurvilinearTSV.Geometry
using CurvilinearTSV.Backends
using StaticArrays
using LinearAlgebra
using SpecialFunctions
using Krylov
using ArnoldiMethod

@testset "CurvilinearTSV Regression Suite" begin
    @testset "Backend dispatch" begin
        cpu_backend = CPUBackend()
        @test cpu_backend isa CPUBackend
        
        @test CPUBackend() isa AbstractBackend
        @test CUDABackend() isa AbstractBackend
        @test CuTileBackend() isa AbstractBackend
    end

    @testset "2D geometry - circle" begin
        circle = Circle2D(1.0)
        @test circle.R == 1.0
        @test circle.center == SVector(0.0, 0.0)
        
        pts = sample_circle_2d(circle, 8)
        @test length(pts) == 8
    end

    @testset "2D geometry - ellipse" begin
        ellipse = Ellipse2D(2.0, 1.0)
        @test ellipse.a == 2.0
        @test ellipse.b == 1.0
        
        pts = sample_ellipse_2d(ellipse, 8)
        @test length(pts) == 8
    end

    @testset "2D geometry - teardrop" begin
        teardrop = Teardrop2D(1.0, 0.5)
        @test teardrop.R == 1.0
        @test teardrop.h == 0.5
        
        pts = sample_teardrop_2d(teardrop, 8)
        @test length(pts) == 8
    end

    @testset "2D geometry - Fourier star" begin
        coefficients = SVector(0.1, 0.05, -0.02)
        star = FourierStar2D(1.0, coefficients)
        @test star.R == 1.0
        @test length(star.coefficients) == 3
        
        # For small perturbations (|coefficients| << R), the contour remains star-shaped (unique solution)
        # This follows from convexity and monotonicity of the radial function r(θ)
        rθs = [star.R + sum(star.coefficients[i] * cos(i * θ) for i in 1:length(star.coefficients)) for θ in LinRange(0, 2π, 8)]
        @test all(r > 0 for r in rθs)
    end

    @testset "3D geometry - sphere" begin
        sphere = Sphere3D(1.0)
        @test sphere.R == 1.0
        @test sphere.center == SVector(0.0, 0.0, 0.0)
        
        pts = sample_sphere_3d(sphere, 27)
        @test length(pts) == 27
    end

    @testset "Backend availability" begin
        @test backend_available(CPUBackend()) == true
    end

    # ---- Boundary integral solver (2D) against closed forms ----
    BIE = CurvilinearTSV.BIE
    eps0 = 8.8541878128e-12; eps_si = 11.7eps0; eps_ox = 3.9eps0; um = 1e-6
    rel(a, b) = abs(a - b) / abs(b)

    @testset "BIE - contour discretization" begin
        for c in (Circle2D(0.3, -0.2, 1.5), Ellipse2D(0.0, 0.0, 2.0, 0.7, 0.4),
                  Teardrop2D(1.0, 0.5), FourierStar2D(1.6, [0.0, 0.0, 0.25]))
            dc = BIE.discretize(c, 128)
            @test all(n -> isapprox(sqrt(n[1]^2 + n[2]^2), 1.0; atol=1e-14), dc.normals)
            # total turning of a simple closed CCW curve: ∮ κ ds = 2π
            @test isapprox(sum(dc.curvatures .* dc.weights), 2pi; rtol=1e-12)
            # divergence theorem: ∮ x·n ds = 2 × area > 0 (outward normals)
            @test sum((dc.pts[j] - c.center)' * dc.normals[j] * dc.weights[j] for j in 1:dc.N) > 0
        end
        @test isapprox(sum(BIE.discretize(Circle2D(2.0), 64).weights), 4pi; rtol=1e-14)
    end

    @testset "BIE - Kress weights and double-layer identity" begin
        # ∫ -1/(2π) ln(2|sin(τ/2)|) dτ = 0, and against cos(τ) gives 1/2
        W = BIE.kress_log_weights(64)
        @test abs(sum(W)) < 1e-14
        @test isapprox(sum(W[k+1] * cos(2pi * k / 64) for k in 0:63), 0.5; atol=1e-14)
        # Gauss: K 1 = -1/2 on any closed contour
        for c in (Teardrop2D(1.0, 0.5), Ellipse2D(0.0, 0.0, 2.0, 0.7, 0.4))
            dc = BIE.discretize(c, 256)
            K = BIE.assemble_dlp_2d(dc, dc; self_curve=true)
            @test maximum(abs.(sum(K, dims=2) .+ 0.5)) < 1e-10
        end
    end

    @testset "BIE - TSV-to-TSV coupling (two cylinders)" begin
        R = 5um
        for (d, N) in ((20um, 64), (12um, 64), (10.5um, 128))
            C = BIE.solve_capacitance_2d_exterior([Circle2D(0.0, 0.0, R), Circle2D(d, 0.0, R)], eps_si; N=N)
            exact = pi * eps_si / acosh(d / (2R))
            @test rel(C[1, 1], exact) < 1e-10
            @test rel(-C[1, 2], exact) < 1e-10
            @test rel(C[2, 1], C[1, 2]) < 1e-10
        end
    end

    @testset "BIE - liner capacitance (coaxial, eccentric)" begin
        a, b = 5um, 5.5um
        for e in (0.0, 0.2um)
            r = BIE.solve_capacitance_2d_coaxial(Circle2D(e, 0.0, a), Circle2D(0.0, 0.0, b), eps_ox; N=128)
            @test rel(r.C, 2pi * eps_ox / acosh((a^2 + b^2 - e^2) / (2a * b))) < 1e-10
            @test abs(r.Q_in + r.Q_out) / r.Q_in < 1e-10
        end
    end

    @testset "BIE - dielectric interface (Cu/SiO2/Si)" begin
        R1, R2, R3 = 5um, 5.5um, 12um
        exact = 1 / (log(R2 / R1) / (2pi * eps_ox) + log(R3 / R2) / (2pi * eps_si))
        r = BIE.solve_multidielectric_2d([Circle2D(0.0, 0.0, R1), Circle2D(0.0, 0.0, R3)], [1.0, 0.0],
                                         [Circle2D(0.0, 0.0, R2)], [eps_ox], [eps_si], [eps_ox, eps_si]; N=128)
        @test rel(r.Q[1], exact) < 1e-10
        @test abs(r.Q[1] + r.Q[2]) / r.Q[1] < 1e-10
        # two lined TSVs: a liner with the permittivity of silicon must not change the bare-pair value
        d = 20um
        pair(eox) = BIE.solve_multidielectric_2d([Circle2D(0.0, 0.0, R1), Circle2D(d, 0.0, R1)], [1.0, 0.0],
                        [Circle2D(0.0, 0.0, R2), Circle2D(d, 0.0, R2)], [eox, eox], [eps_si, eps_si], [eox, eox]; N=128).Q
        bare = pi * eps_si / acosh(d / (2R1))
        @test rel(pair(eps_si)[1], bare) < 1e-10
        Qox = pair(eps_ox)
        @test Qox[1] < bare                       # low-k liner reduces coupling
        @test rel(Qox[1], 2.124303336e-10) < 1e-8 # regression value (N-converged)
    end

    @testset "BIE - curvilinear TSV pair + trace" begin
        curves = [Teardrop2D(0.0, 0.0, 4um, 2um), Teardrop2D(20um, 0.0, 4um, 2um), Ellipse2D(10um, 14um, 3um, 0.6um, 0.0)]
        C64 = BIE.solve_capacitance_2d_exterior(curves, eps_si; N=64)
        C256 = BIE.solve_capacitance_2d_exterior(curves, eps_si; N=256)
        @test maximum(abs.(C64 - C256)) / maximum(abs.(C256)) < 1e-10
        @test maximum(abs.(C256 - C256')) / maximum(abs.(C256)) < 1e-12
        @test maximum(abs.(sum(C256, dims=1))) / C256[1, 1] < 1e-12
        @test all(C256[i, i] > 0 for i in 1:3) && all(C256[i, j] < 0 for i in 1:3, j in 1:3 if i != j)
    end

    @testset "BIE - cylindrical depletion (Poisson)" begin
        # ∇²φ = k with φ(r_dep)=0 and φ(r_ox)=ψ_s must give zero field at the depletion edge
        q = 1.602176634e-19; NA = 1e21
        rox, rdep = 5.5um, 6.5um
        k = q * NA / eps_si
        psi_s = k / 4 * (rox^2 - rdep^2 + 2rdep^2 * log(rdep / rox))
        r = BIE.solve_poisson_2d_annular(Circle2D(0.0, 0.0, rox), Circle2D(0.0, 0.0, rdep),
                                         psi_s, 0.0, -q * NA, eps_si; N=128)
        E_ox = k / 2 * (rox^2 - rdep^2) / rox      # φ'(r_ox) from the closed form
        @test maximum(abs.(r.dn_out)) / abs(E_ox) < 1e-9
        @test maximum(abs.(r.dn_in .- E_ox)) / abs(E_ox) < 1e-9
    end
end
