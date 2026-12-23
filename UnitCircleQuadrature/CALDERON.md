# Calderón preconditioners for electromagnetic integral equations

This note explains the Calderón-preconditioner literature behind the Valdés–Andriulli–Cools–Michielssen
(2011) paper listed on Greengard's EM-design page. It also covers the Greengard group's alternative
formulations, which attack the same failures by other means. A Julia demo
([julia/calderon_2d_demo.jl](julia/calderon_2d_demo.jl)) reproduces the key effects in 2D on the
same elliptical pillar used in Example A.

## 1. The problem: the EFIE is a first-kind equation with two operator orders

For a PEC surface Γ with surface current **J**, the electric field integral equation is

  T**J** = −n×**E**ⁱⁿᶜ,  T**J** = ik n×∫ G **J** + (1/ik) n×∇_Γ ∫ G ∇_Γ·**J**,  G = e^{ik|x−y|}/4π|x−y|.

- The vector-potential part has operator order −1. It smooths, so its eigenvalues go to 0 like h.
- The scalar-potential part has order +1. It acts like a derivative, so its eigenvalues grow like 1/h.

This mix of orders causes the three classic breakdowns:

| breakdown | cause | symptom |
|---|---|---|
| dense discretisation | order +1 and order −1 parts together | cond(T) ~ 1/h², iteration count grows with mesh refinement |
| low frequency | the two parts scale like k and 1/k | cond ~ 1/k², and the solenoidal (loop) current is lost in round-off |
| interior resonance | T is not injective at interior cavity eigenfrequencies | spurious solutions near those k |

The MFIE, ½ + K, is second kind and so does not break down under refinement. It is resonant,
though, and less accurate with RWG elements. The CFIE combines the two and removes the resonances,
but it inherits the EFIE's 1/h² conditioning.

## 2. The Calderón identities

Let C = [[½ − K, V], [W, ½ + K′]] be the Calderón projector, built from the single-layer (V),
double-layer (K), adjoint double-layer (K′) and hypersingular (W) operators. It is a projector, so
C² = C. Its off-diagonal blocks give

  V W = ¼ I − K²,  W V = ¼ I − K′².

For Maxwell's equations the EFIE operator is its own partner:

  T ∘ T = −¼ I + K²  (K is the MFIE operator).

T has mixed orders ±1, but T² is identity plus a compact operator on smooth surfaces. Using T to
precondition T gives a second-kind operator whose spectrum clusters, so the iteration count no
longer depends on h. That is the whole idea of Calderón preconditioning. The rest of the
literature deals with three things:

- discretising T² stably,
- the static nullspaces of ½ ± K, which return at low frequency and on multiply connected bodies,
- resonances and penetrable materials.

## 3. The papers, in logical order

Only the Valdés et al. citation comes from Greengard's page. I wrote the rest from memory, so
check volume and page numbers before you cite them.

**Foundations: operator preconditioning**
1. O. Steinbach, W. L. Wendland, "The construction of some efficient preconditioners in the boundary element method," *Adv. Comput. Math.* 9 (1998) 191–216. An operator of order +s preconditions one of order −s (for example W for V). The discrete product needs the inverse Gram matrix between the two spaces.
2. R. Hiptmair, "Operator preconditioning," *Comput. Math. Appl.* 52 (2006) 699–706. Gives the abstract rule: the product C·G⁻¹·A is well conditioned if C and A are coercive on dual spaces and the Gram matrix G of the duality pairing is uniformly inf-sup stable. Every later paper satisfies this condition.

**Calderón for the EFIE**

3. S. H. Christiansen, J.-C. Nédélec, "A preconditioner for the electric field integral equation based on Calderón formulas," *SIAM J. Numer. Anal.* 40 (2002) 1100–1135. The first analysis of T² as an EFIE preconditioner, and of the discrete dual-space problem: RWG functions are div-conforming, and n×RWG is not a stable dual for them.
4. H. Contopanagos, B. Dembart, M. Epton, J. Ottusch, V. Rokhlin, J. Visher, S. Wandzura, "Well-conditioned boundary integral equations for three-dimensional electromagnetic scattering," *IEEE TAP* 50 (2002) 1824–1830. Proposes the T² formulation with a complex-wavenumber regulariser, aimed at high-order Nyström discretisations.
5. R. J. Adams, "Physical and analytical properties of a stabilized electric field integral equation," *IEEE TAP* 52 (2004) 362–372. Analyses the T²-type EFIE and its low-frequency and resonance behaviour.
6. A. Buffa, S. H. Christiansen, "A dual finite element complex on the barycentric refinement," *Math. Comp.* 76 (2007) 1743–1769. Builds the **Buffa–Christiansen (BC)** functions on the barycentric refinement. They are div-conforming, quasi-curl-conforming, and in stable n× duality with RWG. This is the discrete ingredient that makes Calderón practical with standard meshes.
7. F. P. Andriulli, K. Cools, H. Bağcı, F. Olyslager, A. Buffa, S. Christiansen, E. Michielssen, "A multiplicative Calderón preconditioner for the electric field integral equation," *IEEE TAP* 56 (2008) 2398–2412. The **CMP**: Z_CMP = T_BC · G_m⁻¹ · T_RWG. T is assembled once on RWG and once on BC functions, and G_m is the sparse mixed RWG/BC Gram matrix. Iteration counts become independent of h, at a cost of roughly 2× per matvec. It still fails at resonances and at low frequency.
8. H. Bağcı, F. P. Andriulli, K. Cools, F. Olyslager, E. Michielssen, "A Calderón multiplicative preconditioner for the combined field integral equation," *IEEE TAP* 57 (2009) 3387–3392. Combines the CMP-EFIE with the MFIE. The result is well conditioned under refinement and free of resonances.

**Low frequency and topology**

9. K. Cools, F. P. Andriulli, F. Olyslager, E. Michielssen, "Nullspaces of MFIE and Calderón preconditioned EFIE operators applied to toroidal surfaces," *IEEE TAP* 57 (2009) 3205–3215. On a torus, ½ ± K has nullspaces made of global harmonic loops. Then T² = −¼ + K² is singular at k → 0 even after preconditioning.
10. J. Yan, J.-M. Jin, Z. Nie, "EFIE analysis of low-frequency problems with loop-star decomposition and Calderón multiplicative preconditioner," *IEEE TAP* 58 (2010) 857–867.
11. F. P. Andriulli, K. Cools, I. Bogaert, E. Michielssen, "On a well-conditioned electric field integral operator for multiply connected geometries," *IEEE TAP* 61 (2013) 2077–2087. Rescales the Calderón EFIE with quasi-Helmholtz projectors (loop, star and global-loop parts). The result is stable in both h and k → 0, including on multiply connected geometries.

**Penetrable objects (the paper on Greengard's page)**

12. F. Valdés, F. P. Andriulli, K. Cools, E. Michielssen, "A Calderón-preconditioned single source combined field integral equation for analyzing scattering from homogeneous penetrable objects," *IEEE TAP* 59 (2011) 2315–2328.
   - For dielectric bodies, the standard PMCHWT uses two unknowns, **J** and **M**, and mixes T-type operators, so it has the same 1/h² problem. Müller's formulation is second kind, but it is less accurate with low-order elements.
   - The paper uses a *single-source* representation: one equivalent current density radiating into the exterior, with the interior field expressed through the interior Calderón projector. That gives a combined-field equation with half the unknowns of PMCHWT.
   - It is preconditioned multiplicatively with BC functions, the same machinery as papers 7–8. The result is resonance-free and keeps h-independent iteration counts.
   - This is the formulation that matches a dielectric metalens pillar (TiO₂, a-Si or GaN): a homogeneous penetrable object.

**The scalar analogue**

13. O. Bruno, T. Elling, C. Turc, "Regularized integral equations and fast high-order solvers for sound-hard acoustic scattering problems," *Int. J. Numer. Meth. Eng.* 91 (2012) 1045–1072. For the scalar Neumann problem, the product V_{iκ}·W (single layer at complex wavenumber times hypersingular) is a second-kind, resonance-free regularisation. It is the 2D/acoustic version of paper 8.

**The Greengard group's alternatives (same goals, different route)**

The Greengard group does not precondition a bad first-kind equation. It picks a representation that
is well conditioned from the start.

14. C. L. Epstein, L. Greengard, "Debye sources and the numerical solution of the time harmonic Maxwell equations," *Comm. Pure Appl. Math.* 63 (2010) 413–463. Part II, with M. O'Neil, is in *CPAM* 66 (2013) 753–789. This is the *generalized Debye source* formulation: two scalar surface unknowns (charge-like densities), giving second-kind equations that are free of low-frequency breakdown and handle topology explicitly.
15. F. Vico, Z. Gimbutas, L. Greengard, M. Ferrando-Bataller, "Overcoming low-frequency breakdown of the magnetic field integral equation," *IEEE TAP* 61 (2013) 1285–1290. Adds charge as an auxiliary unknown.
16. F. Vico, L. Greengard, Z. Gimbutas, "Boundary integral equation analysis on the sphere," *Numer. Math.* 128 (2014) 463–487. Computes the exact spectra of the combined-field and Calderón-preconditioned operators in vector spherical harmonics, as a benchmark for their conditioning. The Fourier-mode checks in the 2D demo below are the 2D counterpart.
17. F. Vico, L. Greengard, Z. Gimbutas, M. Ferrando, "The decoupled potential integral equation for time-harmonic electromagnetic scattering," *CPAM* 69 (2016) 771–812 (arXiv:1404.0749). The **DPIE** uses the Lorenz-gauge potentials **A** and φ as unknowns, giving separate vector and scalar second-kind equations. These are resonance-free, have no low-frequency breakdown and are valid for any topology. The group now uses it as the default formulation.

**How to choose**
- With an existing RWG MoM code, use the CMP or the Calderón CFIE (papers 7, 8 and 11; paper 12 for dielectrics). It is a small change: add a BC basis and one sparse Gram solve.
- With a high-order Nyström or QBX code, as the Greengard group uses, DPIE or Debye sources avoid the dual-basis machinery entirely.

## 4. The 2D demo: what it shows

In 2D (z-invariant geometry) Maxwell's equations split into two scalar problems:

- the TM-EFIE is the single layer V (order −1),
- the TE-EFIE is the hypersingular operator W (order +1).

So "TE preconditions TM": W V = ¼ − K′². The demo discretises V, K′ and W by Nyström with Kress's
log-split quadrature, which is the trapezoid rule on the unit circle (the Lebesgue Szegő rule of
our library) plus a log correction. W comes from Maue's formula, with spectral derivatives. The
ellipse is the same as in Example A: semi-axes 1.4 × 0.6.

**Checks**
- V, W and K′ match their analytic Fourier-mode eigenvalues on the circle to 1e-14.
- The identity W V = ¼ − K′² holds on the ellipse to 1e-14.

**1. Mesh refinement (k = 2).** cond(V) and cond(W) grow like N. cond(W V) stays at 2.98 for every
N from 33 to 1025. GMRES needs 9 iterations with the preconditioner and 23–28 without. The
plain-V iteration count barely grows because 2D V is only mildly ill-posed: cond ~ N, not N².

The discrete product also has a trap, which the demo exposes. With an **even** number of points,
the Fourier derivative maps the Nyquist mode to zero. The discrete W then has a spurious null
vector, and cond(W V) grows like N² (123 → 151 293). The same quadrature with **odd** N has no
such mode.

This is the 2D counterpart of the 3D dual-basis problem (paper 3): the operator *product* is only
well conditioned if the two discretisations are in stable duality. Odd N does that here. In 3D,
BC functions do it.

**2. Low frequency (N = 257).** cond(W) ~ 1/k² (from 5e2 to 3e14). The Calderón product is far
better but still degrades: σ_min(W V) ~ k² log(1/k). This is because ¼ − K′² becomes singular as
k → 0: the Laplace K′ has eigenvalue −½ on the equilibrium density. This is the static nullspace
of papers 9 and 11 in its 2D form. The cure is the quasi-Helmholtz rescaling of paper 11, or a
charge/Debye representation (papers 14, 15 and 17).

**3. Resonances.** σ_min of V, W and W V all dip at interior eigenvalues of the ellipse (sweep
minima 2e-4, 1.6e-5 and 1.8e-5). W V = (½ − K′)(½ + K′) inherits the dips of both factors: 21 of
them below 1e-2 for k from 0.5 to 8. Calderón preconditioning does *not* remove resonances. The combined operator
½ + K′ − ikV keeps σ_min ≥ 0.42 over the whole sweep, k from 0.5 to 8. That is why papers 8 and
12 combine the Calderón-preconditioned EFIE with an MFIE-type term.

Plots: [julia/fig_calderon_2d.png](julia/fig_calderon_2d.png). Log:
[julia/calderon_output.txt](julia/calderon_output.txt).

## 5. Relevance to a nonlinear metalens FDTD solver

- **FDTD does not solve integral equations.** Calderón preconditioning helps only if you add an IE
  component. Examples:
  - a MoM/BEM solver for the meta-atom library (pillar transmission vs radius, over a periodic unit cell),
  - an FDTD–IE hybrid truncation, where an IE replaces the PML,
  - near-to-far transforms over surfaces close to the pillars.
- **For dielectric pillars**, the relevant formulations are paper 12 (Calderón single-source CFIE)
  or DPIE/Debye-type second-kind formulations (papers 14 and 17). Plain PMCHWT will show the 1/h²
  iteration growth as the pillar mesh is refined.
- **The quadrature work feeds in directly.**
  - The Nyström matrices in the demo are unit-circle quadrature: the trapezoid (Lebesgue Szegő) rule plus a log-singular correction.
  - Evaluating fields close to the pillar surface, where χ(3) hot spots live, is the near-singular problem of Example A. The rational and Poisson-measure Szegő rules solve it exactly for the quasi-static (Laplace) case.
  - For full-wave Helmholtz there is no conformal invariance, and QBX (Greengard's "quadrature methods" page) is the standard tool.
