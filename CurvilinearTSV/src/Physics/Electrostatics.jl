# 2D & 3D Electrostatics BIE Solvers:
# - Single-region & multi-conductor Laplace capacitance matrix extraction (exterior AND interior shielded/coaxial)
# - Piecewise-homogeneous dielectric transmission BIE (Cu + SiO2 + Depleted Si + Lossy Si)
# - Constant-charge Poisson BIE via exact biharmonic volume-to-boundary reduction

function solve_capacitance_2d_exterior(curves::AbstractVector{<:AbstractCurve2D}, eps_bg::Float64;
                                       N::Int=64, backend::AbstractBackend=CPUBackend())
    M = length(curves)
    M >= 2 || throw(ArgumentError("2D exterior capacitance requires >= 2 conductors for charge neutrality"))
    dcurves = [discretize(c, N) for c in curves]
    ntot = M * N
    A = zeros(Float64, ntot + 1, ntot + 1)

    for a in 1:M
        ra = ((a - 1) * N + 1):(a * N)
        for b in 1:M
            rb = ((b - 1) * N + 1):(b * N)
            A[ra, rb] = assemble_slp_2d(dcurves[a], dcurves[b], backend; self_curve=(a == b))
        end
        A[ra, ntot + 1] .= 1.0
        A[ntot + 1, ra] .= dcurves[a].weights
    end
    A[ntot + 1, ntot + 1] = 0.0

    RHS = zeros(Float64, ntot + 1, M)
    for k in 1:M
        rk = ((k - 1) * N + 1):(k * N)
        RHS[rk, k] .= 1.0
    end
    Sol = solve_linear_system(A, RHS, backend)

    C = zeros(Float64, M, M)
    for k in 1:M, a in 1:M
        ra = ((a - 1) * N + 1):(a * N)
        C[a, k] = eps_bg * dot(dcurves[a].weights, @view Sol[ra, k])
    end
    return C
end

function solve_capacitance_2d_coaxial(inner_curve::AbstractCurve2D, outer_curve::AbstractCurve2D,
                                      eps_diel::Float64; N::Int=64,
                                      backend::AbstractBackend=CPUBackend())
    dc_in = discretize(inner_curve, N)
    dc_out = discretize(outer_curve, N)
    A = zeros(Float64, 2N + 1, 2N + 1)
    A[1:N, 1:N] = assemble_slp_2d(dc_in, dc_in, backend; self_curve=true)
    A[1:N, N+1:2N] = assemble_slp_2d(dc_in, dc_out, backend; self_curve=false)
    A[N+1:2N, 1:N] = assemble_slp_2d(dc_out, dc_in, backend; self_curve=false)
    A[N+1:2N, N+1:2N] = assemble_slp_2d(dc_out, dc_out, backend; self_curve=true)
    A[1:2N, 2N+1] .= 1.0
    A[2N+1, 1:N] .= dc_in.weights
    A[2N+1, N+1:2N] .= dc_out.weights

    rhs = zeros(Float64, 2N + 1)
    rhs[1:N] .= 1.0
    sol = solve_linear_system(A, rhs, backend)
    Q_in = eps_diel * dot(dc_in.weights, @view sol[1:N])
    Q_out = eps_diel * dot(dc_out.weights, @view sol[N+1:2N])
    return (C=Q_in, Q_in=Q_in, Q_out=Q_out, rho_in=sol[1:N], rho_out=sol[N+1:2N],
            phi0=sol[2N+1], dc_in=dc_in, dc_out=dc_out)
end

function solve_multidielectric_2d(conductors::AbstractVector{<:AbstractCurve2D},
                                  voltages::AbstractVector{<:Number},
                                  interfaces::AbstractVector{<:AbstractCurve2D},
                                  eps_in_list::AbstractVector{<:Number},
                                  eps_out_list::AbstractVector{<:Number},
                                  eps_adj::AbstractVector{<:Number};
                                  N::Int=64, backend::AbstractBackend=CPUBackend(),
                                  enclosed::Bool=false,
                                  Q_fixed::Union{Nothing,AbstractVector{<:Number}}=nothing)
    Mc = length(conductors)
    Mi = length(interfaces)
    Mtot = Mc + Mi
    dcs = vcat([discretize(c, N) for c in conductors], [discretize(c, N) for c in interfaces])

    T = promote_type(Float64, eltype(voltages), eltype(eps_in_list), eltype(eps_out_list), eltype(eps_adj))
    ntot = Mtot * N
    A = zeros(T, ntot + 1, ntot + 1)
    rhs = zeros(T, ntot + 1)

    for a in 1:Mc
        ra = ((a - 1) * N + 1):(a * N)
        for b in 1:Mtot
            rb = ((b - 1) * N + 1):(b * N)
            A[ra, rb] .= assemble_slp_2d(dcs[a], dcs[b], backend; self_curve=(a == b))
        end
        A[ra, ntot + 1] .= one(T)
        rhs[ra] .= T(voltages[a])
    end

    for m in 1:Mi
        a = Mc + m
        ra = ((a - 1) * N + 1):(a * N)
        ea = T(eps_in_list[m])
        eb = T(eps_out_list[m])
        qf = Q_fixed === nothing ? zero(T) : T(Q_fixed[m])
        for b in 1:Mtot
            rb = ((b - 1) * N + 1):(b * N)
            Kmat = assemble_adlp_2d(dcs[a], dcs[b], backend; self_curve=(a == b))
            A[ra, rb] .= (ea - eb) .* Kmat
        end
        for j in 1:N
            A[ra[j], ra[j]] += 0.5 * (ea + eb)
        end
        rhs[ra] .= qf
    end

    # When `enclosed == true` (outermost conductor is an enclosing shield), enforce zero net free charge on conductors;
    # otherwise enforce total free + bound charge neutrality across all contours so log|x| vanishes at ∞.
    n_neut = enclosed ? Mc : Mtot
    for b in 1:n_neut
        rb = ((b - 1) * N + 1):(b * N)
        A[ntot + 1, rb] .= dcs[b].weights
    end
    A[ntot + 1, ntot + 1] = zero(T)
    rhs[ntot + 1] = zero(T)

    sol = solve_linear_system(A, rhs, backend)
    Q_cond = Vector{T}(undef, Mc)
    for a in 1:Mc
        ra = ((a - 1) * N + 1):(a * N)
        Q_cond[a] = T(eps_adj[a]) * dot(dcs[a].weights, @view sol[ra])
    end
    return (Q=Q_cond, rho=sol[1:ntot], phi0=sol[ntot + 1], dcurves=dcs, N=N, Mc=Mc, Mi=Mi)
end

function biharmonic_volume_potential_2d(x_pts::AbstractVector{SVector{2,Float64}},
                                        outer_dc::DiscretizedCurve2D,
                                        inner_dc::Union{Nothing,DiscretizedCurve2D},
                                        rho0_over_eps::Float64)
    M = length(x_pts)
    phiV = zeros(Float64, M)
    @inbounds for i in 1:M
        xi = x_pts[i]
        s = 0.0
        for j in 1:outer_dc.N
            s += dpsi_dn_2d(xi, outer_dc.pts[j], outer_dc.normals[j]) * outer_dc.weights[j]
        end
        if inner_dc !== nothing
            for j in 1:inner_dc.N
                s -= dpsi_dn_2d(xi, inner_dc.pts[j], inner_dc.normals[j]) * inner_dc.weights[j]
            end
        end
        phiV[i] = rho0_over_eps * s
    end
    return phiV
end

function biharmonic_volume_normal_grad_2d(tgt_dc::DiscretizedCurve2D,
                                          outer_dc::DiscretizedCurve2D,
                                          inner_dc::Union{Nothing,DiscretizedCurve2D},
                                          rho0_over_eps::Float64;
                                          backend::AbstractBackend=CPUBackend())
    function _signed_contrib(src::DiscretizedCurve2D, sgn::Float64)
        V = assemble_slp_2d(tgt_dc, src, backend; self_curve=(tgt_dc === src))
        nx_c = [p[1] for p in src.normals]
        ny_c = [p[2] for p in src.normals]
        gx = V * nx_c
        gy = V * ny_c
        out = Vector{Float64}(undef, tgt_dc.N)
        @inbounds for i in 1:tgt_dc.N
            out[i] = -sgn * (tgt_dc.normals[i][1] * gx[i] + tgt_dc.normals[i][2] * gy[i])
        end
        return out
    end
    g = _signed_contrib(outer_dc, 1.0)
    if inner_dc !== nothing
        g .+= _signed_contrib(inner_dc, -1.0)
    end
    return rho0_over_eps .* g
end

function solve_poisson_2d_annular(inner_curve::AbstractCurve2D, outer_curve::AbstractCurve2D,
                                  v_in::Float64, v_out::Float64, rho0::Float64, eps_diel::Float64;
                                  N::Int=64, backend::AbstractBackend=CPUBackend())
    dc_in = discretize(inner_curve, N)
    dc_out = discretize(outer_curve, N)
    c0 = rho0 / eps_diel
    r0 = hasproperty(inner_curve, :center) ? inner_curve.center : SVector(0.0, 0.0)
    phi_p_in = [-0.25 * c0 * dot(p - r0, p - r0) for p in dc_in.pts]
    phi_p_out = [-0.25 * c0 * dot(p - r0, p - r0) for p in dc_out.pts]

    A = zeros(Float64, 2N + 1, 2N + 1)
    A[1:N, 1:N] = assemble_slp_2d(dc_in, dc_in, backend; self_curve=true)
    A[1:N, N+1:2N] = assemble_slp_2d(dc_in, dc_out, backend; self_curve=false)
    A[N+1:2N, 1:N] = assemble_slp_2d(dc_out, dc_in, backend; self_curve=false)
    A[N+1:2N, N+1:2N] = assemble_slp_2d(dc_out, dc_out, backend; self_curve=true)
    A[1:2N, 2N+1] .= 1.0
    A[2N+1, 1:N] .= dc_in.weights
    A[2N+1, N+1:2N] .= dc_out.weights

    rhs = zeros(Float64, 2N + 1)
    rhs[1:N] .= v_in .- phi_p_in
    rhs[N+1:2N] .= v_out .- phi_p_out
    sol = solve_linear_system(A, rhs, backend)
    rho_in, rho_out, phi0 = sol[1:N], sol[N+1:2N], sol[2N+1]

    K_in_in = assemble_adlp_2d(dc_in, dc_in, backend; self_curve=true)
    K_in_out = assemble_adlp_2d(dc_in, dc_out, backend; self_curve=false)
    K_out_in = assemble_adlp_2d(dc_out, dc_in, backend; self_curve=false)
    K_out_out = assemble_adlp_2d(dc_out, dc_out, backend; self_curve=true)

    dn_p_in = [-0.5 * c0 * dot(dc_in.pts[i] - r0, dc_in.normals[i]) for i in 1:N]
    dn_p_out = [-0.5 * c0 * dot(dc_out.pts[i] - r0, dc_out.normals[i]) for i in 1:N]
    dn_in = (K_in_in * rho_in + K_in_out * rho_out .- 0.5 .* rho_in) .+ dn_p_in
    dn_out = (K_out_in * rho_in + K_out_out * rho_out .+ 0.5 .* rho_out) .+ dn_p_out

    return (dc_in=dc_in, dc_out=dc_out, rho_in=rho_in, rho_out=rho_out, phi0=phi0,
            dn_in=dn_in, dn_out=dn_out, r0=r0, c0=c0)
end

# --- 3D Electrostatics BIE Solvers (Isolated, Shielded/Coaxial, and Disjoint Multi-Conductor) ---

function solve_capacitance_3d_isolated(mesh::SurfaceMesh3D, eps_bg::Float64;
                                       backend::AbstractBackend=CPUBackend(), n_duffy::Int=12)
    ops = assemble_bie_3d(mesh, mesh, backend; n_duffy=n_duffy)
    rhs = ones(Float64, length(mesh.pts))
    rho = solve_linear_system(ops.V, rhs, backend)
    Q = eps_bg * dot(mesh.weights, rho)
    return (C=Q, rho=rho, mesh=mesh)
end

"""
    solve_capacitance_3d_coaxial(mesh_in::SurfaceMesh3D, mesh_out::SurfaceMesh3D, eps_diel;
                                 backend=CPUBackend(), n_duffy=12)

Exact interior 3D capacitance `[F]` between an inner 3D conductor `mesh_in` (at `V = 1`) enclosed inside
a hollow outer shield `mesh_out` (at `V = 0`) filled with `eps_diel` (e.g., concentric spheres
`C = 4π ε R_in R_out / (R_out - R_in)` or a 3D TSV inside a cylindrical ground shield).
Augments the system with potential offset `φ_0` and interior charge neutrality `Q_in + Q_out = 0` so no
spurious exterior charge forms on the outside of `mesh_out`.
"""
function solve_capacitance_3d_coaxial(mesh_in::SurfaceMesh3D, mesh_out::SurfaceMesh3D, eps_diel::Float64;
                                      backend::AbstractBackend=CPUBackend(), n_duffy::Int=12)
    nin, nout = length(mesh_in.pts), length(mesh_out.pts)
    ntot = nin + nout
    A = zeros(Float64, ntot + 1, ntot + 1)
    A[1:nin, 1:nin]         = assemble_bie_3d(mesh_in, mesh_in, backend; n_duffy=n_duffy).V
    A[1:nin, (nin+1):ntot]  = assemble_bie_3d(mesh_in, mesh_out, backend; n_duffy=n_duffy).V
    A[(nin+1):ntot, 1:nin]  = assemble_bie_3d(mesh_out, mesh_in, backend; n_duffy=n_duffy).V
    A[(nin+1):ntot, (nin+1):ntot] = assemble_bie_3d(mesh_out, mesh_out, backend; n_duffy=n_duffy).V
    A[1:ntot, ntot + 1] .= 1.0
    A[ntot + 1, 1:nin] .= mesh_in.weights
    A[ntot + 1, (nin+1):ntot] .= mesh_out.weights

    rhs = zeros(Float64, ntot + 1)
    rhs[1:nin] .= 1.0
    sol = solve_linear_system(A, rhs, backend)
    Q_in  = eps_diel * dot(mesh_in.weights, @view sol[1:nin])
    Q_out = eps_diel * dot(mesh_out.weights, @view sol[(nin+1):ntot])
    return (C=Q_in, Q_in=Q_in, Q_out=Q_out, rho_in=sol[1:nin], rho_out=sol[(nin+1):ntot], phi0=sol[ntot + 1])
end

"""
    solve_capacitance_3d_multi(meshes, eps_bg; backend=CPUBackend(), n_duffy=12, enclosed=false) -> Matrix{Float64}

Computes the `M × M` 3D Maxwell capacitance matrix `[F]` for `M` 3D conductors:
- `enclosed = false` (default): `M` disjoint 3D conductors (e.g., micro-bumps or unshielded 3D TSVs) in an
  unbounded homogeneous background `eps_bg` referenced to `φ(∞) = 0`;
- `enclosed = true`: interior shielded system where one conductor encloses the others, enforcing interior
  gauge invariance & charge neutrality `Σ_a Q_a = 0` (`C * 1 = 0`) without exterior charge on the shield's outside.
"""
function solve_capacitance_3d_multi(meshes::AbstractVector{SurfaceMesh3D}, eps_bg::Float64;
                                    backend::AbstractBackend=CPUBackend(), n_duffy::Int=12,
                                    enclosed::Bool=false)
    M = length(meshes)
    counts = [length(m.pts) for m in meshes]
    offsets = cumsum(vcat(0, counts))
    ntot = offsets[end]
    nd = enclosed ? ntot + 1 : ntot
    V = zeros(Float64, nd, nd)
    for a in 1:M
        ra = (offsets[a] + 1):offsets[a + 1]
        for b in 1:M
            rb = (offsets[b] + 1):offsets[b + 1]
            ops = assemble_bie_3d(meshes[a], meshes[b], backend; n_duffy=n_duffy)
            V[ra, rb] = ops.V
        end
        if enclosed
            V[ra, ntot + 1] .= 1.0
            V[ntot + 1, ra] .= meshes[a].weights
        end
    end
    RHS = zeros(Float64, nd, M)
    for k in 1:M
        rk = (offsets[k] + 1):offsets[k + 1]
        RHS[rk, k] .= 1.0
    end
    Sol = solve_linear_system(V, RHS, backend)
    C = zeros(Float64, M, M)
    for k in 1:M, a in 1:M
        ra = (offsets[a] + 1):offsets[a + 1]
        C[a, k] = eps_bg * dot(meshes[a].weights, @view Sol[ra, k])
    end
    return C
end

function solve_poisson_3d_shell(mesh_in::SurfaceMesh3D, mesh_out::SurfaceMesh3D,
                                v_in::Float64, v_out::Float64, rho0::Float64, eps_diel::Float64;
                                backend::AbstractBackend=CPUBackend(), n_duffy::Int=12)
    nin, nout = length(mesh_in.pts), length(mesh_out.pts)
    ntot = nin + nout
    c0 = rho0 / eps_diel
    r0 = sum(mesh_in.pts) / nin
    phi_p_in = [-c0 / 6.0 * dot(p - r0, p - r0) for p in mesh_in.pts]
    phi_p_out = [-c0 / 6.0 * dot(p - r0, p - r0) for p in mesh_out.pts]

    ops_ii = assemble_bie_3d(mesh_in, mesh_in, backend; need_adlp=true, n_duffy=n_duffy)
    ops_io = assemble_bie_3d(mesh_in, mesh_out, backend; need_adlp=true, n_duffy=n_duffy)
    ops_oi = assemble_bie_3d(mesh_out, mesh_in, backend; need_adlp=true, n_duffy=n_duffy)
    ops_oo = assemble_bie_3d(mesh_out, mesh_out, backend; need_adlp=true, n_duffy=n_duffy)

    # Interior shell gauge-invariant system (φ_0 + V ρ = v - φ_p, ∫ ρ_in + ∫ ρ_out = 0)
    A = zeros(Float64, ntot + 1, ntot + 1)
    A[1:nin, 1:nin]               = ops_ii.V
    A[1:nin, (nin+1):ntot]        = ops_io.V
    A[(nin+1):ntot, 1:nin]        = ops_oi.V
    A[(nin+1):ntot, (nin+1):ntot] = ops_oo.V
    A[1:ntot, ntot + 1] .= 1.0
    A[ntot + 1, 1:nin] .= mesh_in.weights
    A[ntot + 1, (nin+1):ntot] .= mesh_out.weights

    rhs = vcat(v_in .- phi_p_in, v_out .- phi_p_out, 0.0)
    sol = solve_linear_system(A, rhs, backend)
    rho_in = sol[1:nin]
    rho_out = sol[(nin+1):ntot]

    dn_p_in = [-(c0 / 3.0) * dot(mesh_in.pts[i] - r0, mesh_in.normals[i]) for i in 1:nin]
    dn_p_out = [-(c0 / 3.0) * dot(mesh_out.pts[i] - r0, mesh_out.normals[i]) for i in 1:nout]
    dn_in = (ops_ii.A * rho_in + ops_io.A * rho_out .- 0.5 .* rho_in) .+ dn_p_in
    dn_out = (ops_oi.A * rho_in + ops_oo.A * rho_out .+ 0.5 .* rho_out) .+ dn_p_out
    Q_in = -eps_diel * dot(mesh_in.weights, dn_in)
    return (Q_in=Q_in, dn_in=dn_in, dn_out=dn_out, rho_in=rho_in, rho_out=rho_out, phi0=sol[ntot + 1])
end
