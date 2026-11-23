# HBM-style channel model: 100 signal lanes.
#   TX (Rs) -> 100 coupled rectilinear top-metal traces over a ground plane
#           -> NDIE x [ teardrop microbump section -> teardrop TSV section -> per-die I/O load ]
#           -> RX (high impedance, at the top die)
#
# Per-unit-length matrices:
#   traces : constant-panel BEM with image ground (rectangular cross-sections)
#   bumps  : spectral BIE on teardrop contours, L' = mu0 eps0 C0'^-1, C' in underfill
#   TSVs   : spectral BIE on teardrop contours for L'; admittance = liner capacitance in series
#            with the lossy-silicon network (sigma + j w eps) * C_si / eps
# Output: frequency response of a victim lane to every lane (for the eye diagram) and
#         50-ohm S-parameters of the victim. Post-processing: hbm_eye.py
#
# Run: julia --project=CurvilinearTSV CurvilinearTSV/test/hbm_channel.jl [outdir] [nx ny]
#
# MODEL STATUS: quasi-TEM, per-unit-length cross-sections, no full-wave or measurement validation.

using CurvilinearTSV
using CurvilinearTSV.Geometry
using LinearAlgebra, Printf
const B = CurvilinearTSV.BIE

const eps0 = B.EPS0; const mu0 = B.MU0; const um = 1e-6
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "hbm_channel_out")
mkpath(outdir)

# ---------------------------------------------------------------- parameters (assumed, HBM-like)
nx = length(ARGS) >= 3 ? parse(Int, ARGS[2]) : 15     # via array columns (every 3rd is ground)
ny = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 10     # via array rows
pitch   = 40um
tsv_R, tsv_h = 2.5um, 1.0um          # Teardrop2D: r(th) = R + (h/2)(1 - cos th)
liner   = 0.5um
h_tsv   = 50um                        # thinned die
bump_R, bump_h = 10um, 2.5um          # teardrop bump cross-section at mid height
h_bump  = 20um
eps_si, sig_si = 11.7eps0, 10.0
eps_ox  = 3.9eps0
eps_uf  = 3.6eps0                     # underfill
ndie    = 8
c_io    = 0.15e-12                    # I/O load per die per lane
tr_w, tr_t, tr_h, tr_pitch = 2um, 2um, 2um, 6um   # top-metal trace over a ground plane
tr_len  = 3e-3
eps_imd = 3.9eps0
sig_cu  = 5.8e7
Rs_tx   = 40.0
Z0      = 50.0
fmax, nf = 25.6e9, 1025               # 25 MHz steps

# ---------------------------------------------------------------- via array
isgnd(ix) = ix % 3 == 0
centers = [((ix - 1) * pitch, (iy - 1) * pitch) for iy in 1:ny for ix in 1:nx]
gnd = [k for (k, (iy, ix)) in enumerate((iy, ix) for iy in 1:ny for ix in 1:nx) if isgnd(ix)]
sig = setdiff(1:length(centers), gnd)
ns = length(sig)
@printf("via array %dx%d at %.0f um pitch: %d signal, %d ground\n", nx, ny, pitch / um, ns, length(gnd))

tsv_metal = [Teardrop2D(c[1], c[2], tsv_R, tsv_h) for c in centers]
tsv_liner = [Teardrop2D(c[1], c[2], tsv_R + liner, tsv_h) for c in centers]
bumps     = [Teardrop2D(c[1], c[2], bump_R, bump_h) for c in centers]

t0 = time()
req_tsv = B.logarithmic_capacity(tsv_metal[1]; N=64)
req_bump = B.logarithmic_capacity(bumps[1]; N=64)
@printf("equivalent HF radius: TSV %.4f um (R=%.1f, R+h=%.1f), bump %.4f um\n", req_tsv / um, tsv_R / um, (tsv_R + tsv_h) / um, req_bump / um)

# TSV: inductance (bare metal contours), liner capacitance, silicon network
Ntsv = 16
L_tsv = B.hf_inductance_2d(tsv_metal, gnd; N=Ntsv).L
Csi_full = B.solve_capacitance_2d_exterior(tsv_liner, eps_si; N=Ntsv)      # all vias, liner outer surface
Csi_full = 0.5 * (Csi_full + Csi_full')
cox = B.solve_capacitance_2d_coaxial(tsv_metal[1], tsv_liner[1], eps_ox; N=128).C
cox_circ = 2pi * eps_ox / log((req_tsv + liner) / req_tsv)
@printf("TSV liner capacitance %.2f pF/m (teardrop BIE); circular estimate with r_eq %.2f pF/m\n", cox * 1e12, cox_circ * 1e12)

# convergence check of the via inductance with nodes per contour
L_tsv_fine = B.hf_inductance_2d(tsv_metal, gnd; N=2Ntsv).L
@printf("TSV L' convergence N=%d vs %d: max rel. change %.1e\n", Ntsv, 2Ntsv, maximum(abs.(L_tsv - L_tsv_fine)) / maximum(abs.(L_tsv_fine)))

# cross-check with partial inductances over the full stack height
h_stack = ndie * (h_tsv + h_bump)
Lp = B.partial_inductance_matrix(centers, req_tsv, h_stack)
L_loop = B.loop_inductance(Lp, sig, gnd) ./ h_stack
mid = argmin([hypot(centers[s][1] - (nx - 1) * pitch / 2, centers[s][2] - (ny - 1) * pitch / 2) for s in sig])
@printf("victim via: L' self %.1f nH/m (2D BIE), %.1f nH/m (partial inductance, %.0f um stack)\n", L_tsv[mid, mid] * 1e9, L_loop[mid, mid] * 1e9, h_stack / um)
@printf("            per die: L = %.2f pH (TSV %.0f um)\n", L_tsv[mid, mid] * h_tsv * 1e12, h_tsv / um)

# bump section
Nb = 32
rb = B.hf_inductance_2d(bumps, gnd; N=Nb)
L_bump = rb.L
C_bump = mu0 * eps_uf * inv(Symmetric(L_bump))
@printf("victim bump: L' %.1f nH/m, C' %.1f pF/m  (per bump %.2f pH, %.2f fF)\n", L_bump[mid, mid] * 1e9, C_bump[mid, mid] * 1e12, L_bump[mid, mid] * h_bump * 1e12, C_bump[mid, mid] * h_bump * 1e15)

# ---------------------------------------------------------------- traces: panel BEM with image ground
function rect_panels(yc, zc, w, t; npw=8, npt=4)
    cs = [(yc - w / 2, zc - t / 2), (yc + w / 2, zc - t / 2), (yc + w / 2, zc + t / 2), (yc - w / 2, zc + t / 2)]
    P = NTuple{3,Float64}[]
    for (a, b, n) in ((cs[1], cs[2], npw), (cs[2], cs[3], npt), (cs[3], cs[4], npw), (cs[4], cs[1], npt)), k in 1:n
        s = (k - 0.5) / n
        push!(P, (a[1] + s * (b[1] - a[1]), a[2] + s * (b[2] - a[2]), hypot(b[1] - a[1], b[2] - a[2]) / n))
    end
    return P
end
function trace_capacitance(n, w, t, h, p, eps)
    panels = NTuple{3,Float64}[]; owner = Int[]
    for i in 1:n
        ps = rect_panels((i - 1) * p, h + t / 2, w, t)
        append!(panels, ps); append!(owner, fill(i, length(ps)))
    end
    N = length(panels)
    P = zeros(N, N)
    for i in 1:N, j in 1:N
        (yi, zi, _) = panels[i]; (yj, zj, Lj) = panels[j]
        r = hypot(yi - yj, zi - zj); ri = hypot(yi - yj, zi + zj)
        direct = i == j ? Lj * (log(Lj / 2) - 1) : Lj * log(r)
        P[i, j] = -(direct - Lj * log(ri)) / (2pi * eps)
    end
    F = lu(P)
    C = zeros(n, n)
    for k in 1:n
        sgm = F \ Float64.(owner .== k)
        for i in 1:N
            C[owner[i], k] += sgm[i] * panels[i][3]
        end
    end
    return 0.5 * (C + C')
end
C0_tr = trace_capacitance(ns, tr_w, tr_t, tr_h, tr_pitch, eps0)
C_tr = C0_tr .* (eps_imd / eps0)
L_tr = mu0 * eps0 * inv(Symmetric(C0_tr))
@printf("trace: C' %.1f pF/m, L' %.1f nH/m, Zc %.1f ohm, Rdc %.2f ohm/mm, nearest-neighbour C'm/C' %.3f\n",
        C_tr[mid, mid] * 1e12, L_tr[mid, mid] * 1e9, sqrt(L_tr[mid, mid] / C_tr[mid, mid]), 1e-3 / (sig_cu * tr_w * tr_t), -C_tr[mid, mid+1] / C_tr[mid, mid])
@printf("extraction time %.1f s\n", time() - t0)

# coupling decay with distance (justifies windowed coupling for very large arrays)
open(joinpath(outdir, "coupling_decay.csv"), "w") do io
    println(io, "kind,distance_um,relative_coupling")
    for j in 1:ns
        j == mid && continue
        d = hypot(centers[sig[j]][1] - centers[sig[mid]][1], centers[sig[j]][2] - centers[sig[mid]][2])
        @printf(io, "tsv_L,%.3f,%.6e\n", d / um, abs(L_tsv[mid, j]) / L_tsv[mid, mid])
        @printf(io, "trace_L,%.3f,%.6e\n", abs(j - mid) * tr_pitch / um, abs(L_tr[mid, j]) / L_tr[mid, mid])
    end
end

# ---------------------------------------------------------------- frequency sweep
perim_tsv = sum(B.discretize(tsv_metal[1], 256).weights)
area_tsv = pi * (tsv_R^2 + tsv_R * tsv_h + 3 * tsv_h^2 / 8)        # area of r = R + (h/2)(1-cos)
perim_bump = sum(B.discretize(bumps[1], 256).weights)
area_bump = pi * (bump_R^2 + bump_R * bump_h + 3 * bump_h^2 / 8)
rac(f, perim, area) = (Rdc = 1 / (sig_cu * area); Rs = sqrt(pi * f * mu0 / sig_cu); sqrt(Rdc^2 + (Rs / perim)^2))

Id = Matrix{ComplexF64}(I, ns, ns)
Zr = zeros(ComplexF64, ns, ns)
section(Z, Y, len) = exp([Zr Z; Y Zr] .* len)        # chain matrix: [V1; I1] = T [V2; I2]
shunt(Y) = [Id Zr; Y Id]
ig = [findfirst(==(g), 1:length(centers)) for g in gnd]

freqs = collect(range(0.0, fmax, length=nf)); freqs[1] = 1e3
H = zeros(ComplexF64, nf, ns)                 # victim RX voltage per unit source on each lane
sp = zeros(ComplexF64, nf, 5)                 # S11, S21(thru), NEXT, FEXT (adjacent trace), FEXT (adjacent via)
smax = 0.0; rec = 0.0
adj_tr = mid + 1
t0 = time()
for (k, f) in enumerate(freqs)
    w = 2pi * f
    # trace
    Ztr = rac(f, 2 * (tr_w + tr_t), tr_w * tr_t) * Id + im * w * L_tr
    Ttr = section(Ztr, im * w * C_tr, tr_len)
    # bump
    Tb = section(rac(f, perim_bump, area_bump) * Id + im * w * L_bump, im * w * C_bump, h_bump)
    # TSV: liner capacitance in series with the silicon network; eliminate the silicon-side nodes
    Ysi = (sig_si / eps_si + im * w) .* Csi_full
    yox = im * w * cox
    Ymetal = yox * I - (yox^2) * inv(Ysi + yox * I)
    Tt = section(rac(f, perim_tsv, area_tsv) * Id + im * w * L_tsv, Ymetal[sig, sig], h_tsv)
    Tdie = Tb * Tt * shunt(im * w * c_io * Id)
    T = Ttr * Tdie^ndie
    A, Bm, Cm, D = T[1:ns, 1:ns], T[1:ns, ns+1:end], T[ns+1:end, 1:ns], T[ns+1:end, ns+1:end]
    # voltage transfer: Vs = (A + Rs C) V2  (RX is high impedance; its load is the last die's c_io)
    e = zeros(ComplexF64, ns); e[mid] = 1
    H[k, :] = transpose(A + Rs_tx * Cm) \ e
    # 50-ohm S-parameters
    den = inv(A + Bm / Z0 + Cm * Z0 + D)
    S11 = (A + Bm / Z0 - Cm * Z0 - D) * den
    S21 = 2 * den
    sp[k, :] = [S11[mid, mid], S21[mid, mid], S11[adj_tr, mid], S21[adj_tr, mid], 0]
    if k % 64 == 1
        S22 = den * (-A + Bm / Z0 - Cm * Z0 + D)
        S12 = (A - Bm / Z0) + (A + Bm / Z0) * S22
        global rec = max(rec, maximum(abs.(S12 - transpose(S21))), maximum(abs.(S11 - transpose(S11))))
        global smax = max(smax, opnorm([S11 S12; S21 S22]))
    end
end
@printf("sweep time %.1f s for %d frequencies\n", time() - t0, nf)
@printf("reciprocity max|S - S^T| = %.2e, passivity sigma_max(S) = %.6f (200-port, sampled)\n", rec, smax)

open(joinpath(outdir, "H_victim.csv"), "w") do io
    for k in 1:nf
        print(io, freqs[k])
        for j in 1:ns
            @printf(io, ",%.9e,%.9e", real(H[k, j]), imag(H[k, j]))
        end
        println(io)
    end
end
open(joinpath(outdir, "S_victim.csv"), "w") do io
    println(io, "f_Hz,S11_dB,S21_dB,NEXT_dB,FEXT_dB")
    for k in 1:nf
        @printf(io, "%.6e,%.4f,%.4f,%.4f,%.4f\n", freqs[k], (20 .* log10.(abs.(sp[k, 1:4]) .+ 1e-30))...)
    end
end
open(joinpath(outdir, "meta.txt"), "w") do io
    println(io, "victim=$(mid - 1)")       # zero-based column index for Python
    println(io, "ns=$ns")
end
for fq in (3.2e9, 4.8e9, 12.8e9)
    k = argmin(abs.(freqs .- fq))
    @printf("f=%5.1f GHz: S11 %.2f dB, S21 %.2f dB, NEXT %.2f dB, FEXT %.2f dB, |H| %.3f\n", freqs[k] / 1e9,
            (20 .* log10.(abs.(sp[k, 1:4])))..., abs(H[k, mid]))
end
