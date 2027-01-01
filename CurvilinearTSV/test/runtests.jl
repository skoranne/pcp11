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

@testset "BIE: high-frequency inductance" begin
    B = CurvilinearTSV.BIE
    G = CurvilinearTSV.Geometry
    um = 1e-6
    # logarithmic capacity: circle -> R, ellipse -> (a+b)/2
    @test isapprox(B.logarithmic_capacity(G.Circle2D(0.3um, -0.2um, 5um)), 5um; rtol=1e-12)
    @test isapprox(B.logarithmic_capacity(G.Ellipse2D(0.0, 0.0, 3um, 0.6um, 0.4); N=128), 1.8um; rtol=1e-10)
    # teardrop: between inscribed and circumscribed radius, converged
    ct = G.Teardrop2D(0.0, 0.0, 2.5um, 1um)
    cap = B.logarithmic_capacity(ct; N=128)
    @test 2.5um < cap < 3.5um
    @test isapprox(B.logarithmic_capacity(ct; N=64), cap; rtol=1e-10)
    # two-wire line: L' = (mu0/pi) acosh(d/2R)
    R, d = 5um, 20um
    r = B.hf_inductance_2d([G.Circle2D(0.0, 0.0, R), G.Circle2D(d, 0.0, R)], [2]; N=64)
    @test isapprox(r.L[1, 1], B.MU0 / pi * acosh(d / (2R)); rtol=1e-12)
    # G-S-G: signal between two returns has lower inductance than with one
    r3 = B.hf_inductance_2d([G.Circle2D(-d, 0.0, R), G.Circle2D(0.0, 0.0, R), G.Circle2D(d, 0.0, R)], [1, 3]; N=64)
    @test r3.L[1, 1] < r.L[1, 1]
    # partial mutual inductance against the Neumann double integral
    h, s = 50um, 40um
    x, w = B.gausslegendre(40)
    z = 0.5h .* (x .+ 1); wz = 0.5h .* w
    neumann = B.MU0 / (4pi) * sum(wz[i] * wz[j] / sqrt((z[i] - z[j])^2 + s^2) for i in 1:40, j in 1:40)
    @test isapprox(B.partial_mutual_inductance(h, s), neumann; rtol=1e-10)
    # loop inductance of one signal with one return: L11 + L22 - 2M
    Lp = B.partial_inductance_matrix([(0.0, 0.0), (d, 0.0)], R, 2000um)
    Ll = B.loop_inductance(Lp, [1], [2])
    @test isapprox(Ll[1, 1], Lp[1, 1] + Lp[2, 2] - 2Lp[1, 2]; rtol=1e-12)
    # long conductors: partial-inductance loop value approaches the 2D thin-wire value
    @test isapprox(Ll[1, 1] / 2000um, B.MU0 / pi * log(d / R); rtol=0.02)
end

@testset "OffsetCurve2D, HBM structures, 50 nm ultra-thin liners & Fibonacci sphere" begin
    B = CurvilinearTSV.BIE
    G = CurvilinearTSV.Geometry
    eps0 = B.EPS0; eps_ox_val = 3.9 * eps0; um = 1e-6; nm = 1e-9

    # Fibonacci golden-angle sphere sampler: sample mean near origin and azimuths span all 4 quadrants evenly
    spts = G.sample_sphere_3d(G.Sphere3D(1.0), 120)
    @test norm(sum(spts) / length(spts)) < 0.03
    quads = [count(p -> (p[1] >= 0) == sx && (p[2] >= 0) == sy, spts) for sx in (true, false) for sy in (true, false)]
    @test all(25 <= q <= 35 for q in quads)

    # HBM structure builders & 60 GHz complex silicon permittivity from Structures.jl
    st = G.TSVMaterialStack()
    esi_60g = G.complex_eps_si(st, 60e9)
    @test real(esi_60g) ≈ st.eps_r_si * eps0
    @test imag(esi_60g) ≈ -st.sigma_si / (2pi * 60e9)
    gsg = G.build_hbm_gsg_array()
    @test length(gsg.tsvs) == 3 && [v.role for v in gsg.tsvs] == [:ground, :signal, :ground]
    diff_arr = G.build_hbm_differential_array()
    @test length(diff_arr.tsvs) == 4 && [v.role for v in diff_arr.tsvs] == [:ground, :signal, :signal, :ground]

    # OffsetCurve2D exact Frenet-Serret normal offset geometry
    td = G.Teardrop2D(0.0, 0.0, 4um, 1.5um)
    oc = G.OffsetCurve2D(td, 50nm)
    ok_reg, min_fac = G.verify_offset_regularity(oc)
    @test ok_reg && min_fac > 0.9
    dc_td = B.discretize(td, 128)
    dc_oc = B.discretize(oc, 128)
    @test isapprox(sum(dc_oc.curvatures .* dc_oc.weights), 2pi; rtol=1e-12)
    # Every point on OffsetCurve2D is displaced strictly by +50 nm along the outward normal of base curve
    @test maximum(norm((dc_oc.pts[j] - dc_td.pts[j]) - 50nm * dc_td.normals[j]) for j in 1:128) < 1e-19

    # 50 nm ultra-thin coaxial liner on 5 um TSV at N = 64 (requires upsample factor ~ 50 >> old clamp 8)
    R_in = 5.0um; R_out = R_in + 50nm
    c_exact = 2pi * eps_ox_val / log(R_out / R_in)
    res_50nm = B.solve_capacitance_2d_coaxial(G.Circle2D(R_in), G.Circle2D(R_out), eps_ox_val; N=64)
    @test abs(res_50nm.C - c_exact) / c_exact < 1e-10
    @test abs(res_50nm.Q_in + res_50nm.Q_out) / res_50nm.Q_in < 1e-11

    # 50 nm OffsetCurve2D teardrop liner N-convergence (N=64 vs N=128)
    c_td_64  = B.solve_capacitance_2d_coaxial(td, oc, eps_ox_val; N=64).C
    c_td_128 = B.solve_capacitance_2d_coaxial(td, oc, eps_ox_val; N=128).C
    @test abs(c_td_64 - c_td_128) / c_td_128 < 1e-9
end

@testset "2D Modified-Helmholtz skin-effect BIE (DC to 60 GHz)" begin
    B = CurvilinearTSV.BIE
    G = CurvilinearTSV.Geometry
    um = 1e-6
    R = 5.0um
    sigma_cu = 5.8e7
    circ = G.Circle2D(R)

    # Compare against exact analytical Kelvin-Bessel internal impedance Z_int = (γ / (2π σ R)) I_0(γ R) / I_1(γ R)
    for f in (1e5, 1e7, 5e8, 2e9, 10e9, 30e9, 60e9)
        ω = 2pi * f
        γ = sqrt(im * ω * B.MU0 * sigma_cu)
        z_exact = (γ / (2pi * sigma_cu * R)) * (besseli(0, γ * R) / besseli(1, γ * R))
        res = B.solve_internal_impedance_2d(circ, f, sigma_cu; N=64)
        @test abs(res.Z_int - z_exact) / abs(z_exact) < 2e-6
        @test abs(res.R_ac - real(z_exact)) / real(z_exact) < 2e-6
    end

    # Teardrop cross-section DC resistance limit R_dc = 1 / (σ Area) and monotone skin-effect growth to 60 GHz
    td = G.Teardrop2D(0.0, 0.0, 4um, 1.5um)
    dc_td = B.discretize(td, 128)
    area_td = 0.5 * sum(dot(dc_td.pts[j], dc_td.normals[j]) * dc_td.weights[j] for j in 1:128)
    r_dc_exact = 1.0 / (sigma_cu * area_td)
    z_10k = B.solve_internal_impedance_2d(td, 1e4, sigma_cu; N=64)
    z_2g  = B.solve_internal_impedance_2d(td, 2e9, sigma_cu; N=64)
    z_60g = B.solve_internal_impedance_2d(td, 60e9, sigma_cu; N=64)
    @test isapprox(z_10k.R_ac, r_dc_exact; rtol=5e-4)
    @test z_60g.R_ac > 3.0 * z_2g.R_ac > 3.0 * z_10k.R_ac
    @test z_60g.L_int < z_2g.L_int

    # Combined multi-conductor skin R(f) + total L_ext + L_int(f)
    rl_60g = B.solve_skin_rl_2d([G.Circle2D(0.0, 0.0, R), G.Circle2D(20um, 0.0, R)], [2], 60e9, sigma_cu; N=64)
    l_ext_exact = (B.MU0 / pi) * acosh(20um / (2R))
    @test rl_60g.L_loop[1, 1] > l_ext_exact
    @test isapprox(rl_60g.R_loop[1, 1], 2.0 * B.solve_internal_impedance_2d(circ, 60e9, sigma_cu; N=64).R_ac; rtol=1e-10)
end

@testset "3D Curvilinear BIE: p-convergence, coaxial shield, Poisson shell & 3D TSV meshing" begin
    B = CurvilinearTSV.BIE
    G = CurvilinearTSV.Geometry
    eps0 = B.EPS0; um = 1e-6

    # 1. Cubed-sphere p-refinement (nsub=1, order = 4 -> 6 -> 8 -> 10) spectral convergence
    c_sph_exact = 4pi * eps0 * 1.0
    errs = Float64[]
    for ord in (4, 6, 8, 10)
        ds = B.discretize_surface(G.Sphere3D(1.0); nsub=1, order=ord)
        ops = B.assemble_bie_3d(ds, ds, CPUBackend(; threaded=true); need_dlp=true)
        @test maximum(abs.(ops.V * ones(length(ds.pts)) .- 1.0)) < 1e-9
        @test maximum(abs.(ops.D * ones(length(ds.pts)) .+ 0.5)) < 1e-9
        c_num = B.solve_capacitance_3d_isolated(ds, eps0).C
        push!(errs, abs(c_num - c_sph_exact) / c_sph_exact)
    end
    @test errs[1] < 2e-5
    @test errs[2] < 1e-8
    @test errs[3] < 1e-10
    @test errs[4] < 1e-12

    # Threaded vs serial assembly parity
    ds4 = B.discretize_surface(G.Sphere3D(1.0); nsub=1, order=4)
    V_th = B.assemble_bie_3d(ds4, ds4, CPUBackend(; threaded=true)).V
    V_se = B.assemble_bie_3d(ds4, ds4, CPUBackend(; threaded=false)).V
    @test maximum(abs.(V_th - V_se)) == 0.0

    # 2. Concentric 3D spheres interior coaxial capacitance & enclosed multi-conductor neutrality
    ds_in  = B.discretize_surface(G.Sphere3D(1.0); nsub=1, order=6)
    ds_out = B.discretize_surface(G.Sphere3D(2.0); nsub=1, order=6)
    c_coax_exact = 4pi * eps0 * (1.0 * 2.0) / (2.0 - 1.0)
    coax = B.solve_capacitance_3d_coaxial(ds_in, ds_out, eps0)
    @test abs(coax.C - c_coax_exact) / c_coax_exact < 1e-7
    @test abs(coax.Q_in + coax.Q_out) / coax.Q_in < 1e-13
    c_enc = B.solve_capacitance_3d_multi([ds_in, ds_out], eps0; enclosed=true)
    @test abs(c_enc[1, 1] - c_coax_exact) / c_coax_exact < 1e-7
    @test norm(c_enc * ones(2)) / norm(c_enc) < 1e-13

    # 3. 3D spherical depletion shell (solve_poisson_3d_shell) against closed-form radial field
    R1, R2 = 1.0, 2.0
    rho0 = -1e-9
    k_val = -rho0 / eps0
    psi_in = (k_val / 6.0) * (R1^2 - R2^2) + (k_val * R2^3 / 3.0) * (1.0 / R1 - 1.0 / R2)
    E_in_exact = (k_val / 3.0) * (R1 - R2^3 / R1^2)
    shell = B.solve_poisson_3d_shell(ds_in, ds_out, psi_in, 0.0, rho0, eps0)
    @test maximum(abs.(shell.dn_out)) / abs(E_in_exact) < 1e-7
    @test maximum(abs.(shell.dn_in .- E_in_exact)) / abs(E_in_exact) < 1e-7

    # 4. 3D CurvilinearTSV3D cylinder & Bosch-scalloped teardrop via meshing + 3D shielded capacitance
    R_v, h_v = 5um, 50um
    mcyl = B.discretize_surface(B.CurvilinearTSV3D(G.Circle2D(R_v), h_v; taper=0.0, scallop_amp=0.0);
                                n_theta=6, n_z=4, order=4, capped=true)
    @test isapprox(B.surface_area(mcyl), 2pi * R_v * h_v + 2pi * R_v^2; rtol=1e-13)
    @test isapprox(B.surface_volume(mcyl), pi * R_v^2 * h_v; rtol=1e-13)

    td_core = G.Teardrop2D(0.0, 0.0, 4um, 1.5um)
    tsv3_in = B.CurvilinearTSV3D(td_core, 40um; taper=0.05, scallop_amp=0.015, scallop_cycles=6)
    tsv3_out = B.CurvilinearTSV3D(G.OffsetCurve2D(td_core, 2.0um), 44um; zmin=-2um, taper=0.05, scallop_amp=0.0)
    m3_in  = B.discretize_surface(tsv3_in;  n_theta=6, n_z=4, order=3, capped=true)
    m3_out = B.discretize_surface(tsv3_out; n_theta=6, n_z=4, order=3, capped=true)
    c3_tsv = B.solve_capacitance_3d_coaxial(m3_in, m3_out, 3.9 * eps0)
    @test c3_tsv.C > 0
    @test abs(c3_tsv.Q_in + c3_tsv.Q_out) / c3_tsv.Q_in < 1e-13
end
