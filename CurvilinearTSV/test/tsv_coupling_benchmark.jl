# TSV-to-TSV and TSV-to-trace coupling benchmarks for the 2D boundary integral formulation.
#
# Run: julia --project=CurvilinearTSV CurvilinearTSV/test/tsv_coupling_benchmark.jl

using CurvilinearTSV
using CurvilinearTSV.Geometry
using LinearAlgebra, Printf
const TSVBIE = CurvilinearTSV.BIE

const eps0 = 8.8541878128e-12
const eps_si = 11.7 * eps0
const eps_ox = 3.9 * eps0
const um = 1e-6
relerr(a, b) = abs(a - b) / abs(b)

println("=== A. Two circular TSVs in homogeneous silicon: C12 = pi*eps/acosh(d/2R) ===")
R = 5um
for d in (20um, 12um, 10.5um), N in (32, 64, 128)
    C = TSVBIE.solve_capacitance_2d_exterior([Circle2D(0.0, 0.0, R), Circle2D(d, 0.0, R)], eps_si; N=N)
    exact = pi * eps_si / acosh(d / (2R))
    @printf("d=%5.1f um N=%3d  C11=%.9e  exact=%.9e  rel.err=%.2e  |C11+C12|/C11=%.1e\n",
            d / um, N, C[1, 1], exact, relerr(C[1, 1], exact), abs(C[1, 1] + C[1, 2]) / C[1, 1])
end

println("\n=== B. Liner capacitance: Cu core inside a conducting shell (oxide filled) ===")
a, b = 5um, 5.5um
for (e, lab) in ((0.0, "concentric"), (0.2um, "eccentric 0.2um")), N in (64, 128, 256)
    r = TSVBIE.solve_capacitance_2d_coaxial(Circle2D(e, 0.0, a), Circle2D(0.0, 0.0, b), eps_ox; N=N)
    exact = 2pi * eps_ox / acosh((a^2 + b^2 - e^2) / (2a * b))
    @printf("%-16s N=%3d  C=%.9e  exact=%.9e  rel.err=%.2e\n", lab, N, r.C, exact, relerr(r.C, exact))
end

println("\n=== C. Cu / SiO2 liner / Si / outer shell: two coaxial capacitors in series ===")
R1, R2, R3 = 5um, 5.5um, 12um
exactC = 1 / (log(R2 / R1) / (2pi * eps_ox) + log(R3 / R2) / (2pi * eps_si))
for N in (64, 128, 256)
    r = TSVBIE.solve_multidielectric_2d([Circle2D(0.0, 0.0, R1), Circle2D(0.0, 0.0, R3)], [1.0, 0.0],
                                        [Circle2D(0.0, 0.0, R2)], [eps_ox], [eps_si], [eps_ox, eps_si]; N=N)
    @printf("N=%3d  Q1=%.9e  exact=%.9e  rel.err=%.2e  (Q1+Q2)/Q1=%.1e\n",
            N, r.Q[1], exactC, relerr(r.Q[1], exactC), (r.Q[1] + r.Q[2]) / r.Q[1])
end

println("\n=== D. Two liner-coated TSVs in silicon (pitch 20 um): liner effect on coupling ===")
d = 20um
function coated_pair(eox, N)
    cond = [Circle2D(0.0, 0.0, 5um), Circle2D(d, 0.0, 5um)]
    intf = [Circle2D(0.0, 0.0, 5.5um), Circle2D(d, 0.0, 5.5um)]
    r = TSVBIE.solve_multidielectric_2d(cond, [1.0, 0.0], intf, [eox, eox], [eps_si, eps_si], [eox, eox]; N=N)
    return r.Q
end
bare = pi * eps_si / acosh(d / (2 * 5um))
for N in (64, 128, 256)
    Qm = coated_pair(eps_si, N)   # liner permittivity = silicon: must reproduce case A
    Qo = coated_pair(eps_ox, N)
    @printf("N=%3d  matched liner: Q1=%.9e (bare exact %.9e, rel.err=%.2e)   oxide liner: Q1=%.9e  Q2=%.9e\n",
            N, Qm[1], bare, relerr(Qm[1], bare), Qo[1], Qo[2])
end

println("\n=== E. Curvilinear: teardrop TSV pair + elliptical trace, Maxwell matrix (F/m) ===")
curves = [Teardrop2D(0.0, 0.0, 4um, 2um), Teardrop2D(20um, 0.0, 4um, 2um), Ellipse2D(10um, 14um, 3um, 0.6um, 0.0)]
Cref = TSVBIE.solve_capacitance_2d_exterior(curves, eps_si; N=512)
for N in (32, 64, 128, 256)
    C = TSVBIE.solve_capacitance_2d_exterior(curves, eps_si; N=N)
    @printf("N=%3d  max rel. change vs N=512: %.2e   asym=%.1e   max|col sum|/C11=%.1e\n",
            N, maximum(abs.(C - Cref)) / maximum(abs.(Cref)), maximum(abs.(C - C')) / maximum(abs.(C)),
            maximum(abs.(sum(C, dims=1))) / C[1, 1])
end
println("C (N=512):"); display(Cref); println()
println("eigenvalues: ", eigvals(Symmetric(0.5 * (Cref + Cref'))))
