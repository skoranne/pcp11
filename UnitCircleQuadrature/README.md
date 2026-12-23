# Szegő and rational Szegő quadrature on the unit circle, with EM examples

This folder implements:

- **[B94]** Bultheel, Hendriksen, González-Vera, Njåstad, *Quadrature formulas on the unit circle based on rational functions*, JCAM 50 (1994).
- **[S15]** Bultheel, Cantero, Cruz-Barroso, *Matrix methods for quadrature formulas on the unit circle. A survey*, JCAM 284 (2015).

It applies them to two problems that come up in a nonlinear-metalens solver. **All code is Julia** (`julia/`). The original Python version is kept in `python/` for reference; both produce the same numbers. A companion explainer, [CALDERON.md](CALDERON.md), covers the Calderón-preconditioner literature, with a Julia demo.

| file (in `julia/`) | content |
|---|---|
| `src/UnitCircleQuadrature.jl` | library: Hessenberg/CMV matrices, Szegő and rational Szegő rules, closed forms |
| `validate_quadrature.jl` | reproduces [S15] Tables 1–4 and Ex. 9.2 (Figs 3–4), plus the [B94] closed forms |
| `em_pec_ellipse_example.jl` | **Example A**: exterior Dirichlet problem for a PEC elliptical pillar, conformally mapped to the disk |
| `em_saturable_harmonics_example.jl` | **Example B**: exact harmonic-balance coefficients of a saturable nonlinearity |
| `calderon_2d_demo.jl` | Calderón preconditioning in 2D (TM/TE EFIE on the same ellipse), see [CALDERON.md](CALDERON.md) |
| `fig_*.png`, `*_output.txt` | figures and logs produced by the scripts |

Run from `julia/` (packages: CairoMakie, SpecialFunctions; `julia --project=. -e 'using Pkg; Pkg.instantiate()'` once):

```bash
julia --project=. -t auto validate_quadrature.jl
```

```bash
julia --project=. -t auto em_pec_ellipse_example.jl
```

```bash
julia --project=. -t auto em_saturable_harmonics_example.jl
```

```bash
julia --project=. -t auto calderon_2d_demo.jl
```

## 1. Theory-to-code map

The integral is `I_μ(f) = ∫_T f dμ`, with μ a probability measure on the unit circle.

| paper | statement | code |
|---|---|---|
| [S15] (3.1), Thm 4.6 | nodes = eig of the unitary truncated Hessenberg `H_n^u` (δ_n → u ∈ T); weights = \|e₁ᵀ eigvec\|² | `szego_hessenberg`, `szego_rule(δ, u; form=:hessenberg)` |
| [S15] (3.2), Thm 4.7 | same with the five-diagonal CMV `C = C_e C_o` | `cmv`, `szego_rule(δ, u; form=:cmv)` |
| [S15] §4.2 | Golub–Meurant: `I_n(f) = e₁ᵀ f(H_n^u) e₁` | `golub_meurant` |
| [S15] (7.1)–(7.2), Thm 7.2, Cor 8.3, Prop 8.4 | rational rule: nodes = eig of the operator Möbius transform of `H_n^u` (or `C_n^u`) with `A = diag(0, α₁…α_{n−1})`, which equals the pencil `(A+H, I+A^H H)`; weights = \|e₁ᵀ eigvec\|² | `mobius_matrix`, `rational_szego_rule` |
| [S15] Thm 8.2 / [B94] Thm 1 | exact on `L_{−(n−1),n−1}`: poles in {α_k} ∪ {1/ᾱ_k}, k ≤ n−1 | used by every test |
| [B94] §3, [S15] Ex 9.2 | **Poisson measure** (harmonic measure of r): δ₁ = −r, δ_k = 0 for k ≥ 2, for **any** α's | `poisson_deltas` |
| Lebesgue measure | δ_k = 0 for any α's | `lebesgue_deltas` |
| [B94] (3.8) | polynomial Szegő rule for the Poisson measure, closed form | `poisson_polynomial_closed_form` |
| [B94] concluding example | α_k ≡ r: Möbius-mapped equispaced nodes, weights 1/n | `poisson_equal_pole_closed_form` |
| field maps | one small eigenproblem per observation point, threaded loop | `em_pec_ellipse_example.jl` |

Implementation notes that the papers leave implicit:

0. **Name.** The Hessenberg builder is `szego_hessenberg`, because `LinearAlgebra` already exports `hessenberg`.

1. **Operator-Möbius ordering.** As printed, [S15] (7.2) reads `ν⁻¹(I + A†H)(H + A)⁻¹ν`. Because `A` and `H` do not commute, that matrix is **not unitary**: the error is O(1) in a random test. The unitary form is
   `V = N⁻¹ (H + A)(I + A^H H)⁻¹ N`, with `N = diag(√(1−|α_k|²))`.
   Its unitarity is checked to 1e-16. It has the same eigenvalues as the pencil of Thm 7.2, and its eigenvectors give the weights.
2. **Parametrisation of u.** Each u ∈ T gives an exact rule. The survey's PORF parameter v = −1 corresponds to our u = +1. For complex v, the printed relation u = ζ_{δ_n}⁻¹(v) did not reproduce Table 4. The rule does match at a fitted u (see §2).
3. **Tiny weights.** Weights are \|eigvec component\|², so they are accurate only to about 1e-16 in absolute terms. Use the Christoffel form `1/Σ|φ_k|²` when relative accuracy on tiny weights matters, for example when estimating the error.
4. For large n, use the structured unitary-Hessenberg/CMV eigensolvers ([S15] refs 40, 41) instead of dense `eig`.

## 2. Validation against the papers

`validate_quadrature.jl`: **60/60 checks pass** (same as the Python version). Full log: `julia/validation_output.txt`.

| test | result |
|---|---|
| [S15] **Table 1**, Rogers–Szegő, n=15, u=1, q ∈ {0.1, 0.5, 0.9}; Hessenberg **and** CMV | nodes and weights match to ~2e-14 for q=0.1 and 0.5. For q=0.9 the table differs from us by 3e-9; our rule reproduces the exact moments q^{k²/2}, \|k\|≤14, to 1e-13, so the difference is round-off in the printed table. The smallest weight (3.53e-12 at θ=π) agrees with the Christoffel formula to 1e-12 relative. |
| [S15] **Tables 2/3**, Chebyshev measure (1−cosθ)dθ/2π, α_k = 1/(k+1), n=7 | Möbius matrix unitary to 7e-16. **f of eq. (9.1) integrates to −1.385700268332733 with relative error ≤ 4e-15**, for Hessenberg and CMV and for every u tried. |
| Table 3 nodes and weights | match to 1e-12 **once two printed angles are corrected**: the node at π is printed as 0, and ±2.05495 as ±1.08664 (π−θ). As printed, Table 3 integrates (9.1) to +7.18; corrected, it gives −1.385700268332734. |
| Table 4 (v = i) | matches our rule (conjugated) at a fitted u = e^{−1.3349i} to 1e-9, with three angles again printed as π−θ. As printed, it integrates (9.1) to 6.98+1.03i; corrected, it gives −1.385700268332735. I could not derive the fitted u from the printed v↔u relation. |
| Golub–Meurant `e₁ᵀ exp(H) e₁` | equals Σλ_j e^{z_j} to 7e-15 |
| [B94] (3.8) closed form, Poisson measure | exact on z^k, \|k\|≤n−1, to 2e-15 (matrix and closed form) |
| [B94] α_k ≡ r | weights all 1/n to 1e-15; exact on rational test functions with poles at r and 1/r̄ |
| [S15] **Ex. 9.2 / Figs 3–4**, f = sin(\|R\|²) with an essential singularity at c_p = 1.1i | n=400: polynomial Szegő stagnates at 6e-5; rational Szegő (α_k = 1/c̄_p) reaches **4e-14**. Nodes cluster at z = i (`fig_validation_ex92.png`). The survey does not print r, so we used r = 0.5. |


## 3. EM example A: a Dirichlet problem conformally mapped to the disk

**PDE.** Quasi-static (sub-wavelength) cross-section of a metal nanopillar with an elliptical cross-section, semi-axes 1.4 × 0.6:

```
Δφ = 0 outside Ω,   φ = V0 on ∂Ω (floating conductor, zero net charge),
φ_inc = −E0·Re z + (1/2π)·Re[p/(z − s)]   (incident field + line dipole at gap d from the tip)
```

The dipole stands for a χ(2)/χ(3) hot-spot source, a quantum emitter, or a neighbouring meta-atom's tip.

The Joukowski map `z = w + c/w` followed by `ζ = 1/w` takes the exterior of Ω to 𝔻. Laplace's equation is conformally invariant, so
`φ_sc(z_obs) = ∫_T G dμ_{ζ_obs}`, where `G = V0 − φ_inc∘Z∘(1/ζ)` and μ_r is the **Poisson (harmonic) measure**.

Two things make this hard, and each paper handles one of them:

1. The Poisson kernel is nearly singular when z_obs is close to the metal, which is where the nonlinear hot spot is. **Fix ([B94] §3):** use the kernel as the *measure*. Its Schur parameters are known in closed form (δ₁ = −ζ_obs, all others 0), so this costs nothing.
2. As the gap closes, the boundary data has a pole approaching T (`|1/w₊| → 1`). **Fix ([S15] Thm 8.2):** G is rational with inside poles {0, 1/w₊, w̄₋}. With that α-cycle, the rule is **exact with n = 4 nodes for every gap**.

Results from `em_pec_ellipse_example.jl`, at the observation point midway across the gap (`exampleA_output.txt`, `fig_A_convergence.png`):

| gap d | 1−\|ζ_obs\| | \|pole\| | trapezoid on g·kernel: n for 1e-10 | Szegő (Poisson measure, α=0) | **rational Szegő** | rational error at n=4 |
|---|---|---|---|---|---|---|
| 0.3 | 1.8e-1 | 0.705 | 134 | 74 | **4** | 2e-15 |
| 0.03 | 2.4e-2 | 0.954 | 1214 | 545 | **4** | 6e-16 |
| 0.003 | 2.5e-3 | 0.995 | 10973 | >1000 (only reaches ~1e-3 at n=1000) | **4** | 9e-15 |

Notes:

- The rational error at n = 4 stays at round-off level (≤ 9e-15) for every gap. The Python run showed up to 2e-13 at d = 0.003; the difference is in the reference sums, not the rule. Adding nodes does not change it (flat blue curve).
- The boundary-condition check (φ_total − V0 at distance ε outside ∂Ω) decreases linearly in ε; dev/ε is the physical normal field (~210 near the dipole). This confirms that the Dirichlet condition is satisfied.
- `fig_A_field_map.png` shows φ and log₁₀|E|/E0 on 140,868 grid points, each from one **4×4** eigenproblem (threaded loop): the tip/dipole hot spot that drives χ(3) is clearly resolved. The Julia run takes about 1¾ min on 16 threads (Python: ~5 min), almost all of it in the n ≤ 1000 dense-eig comparison curves.
- `fig_A_nodes.png` (n=24, d=0.03): both rules put their heaviest weights at the tip, because the Poisson measure already does that. The rational rule additionally packs about 8 nodes into the narrow arc facing the dipole, which is where the data's pole lives, and spreads the remaining weight more evenly.


## 4. EM example B: harmonic balance for a saturable nonlinearity

**Problem.** Harmonic balance for a saturable medium, P = χE/(1+E²/E_s²) with E = A cosθ. You need the Fourier coefficients c_k = ∫_T P(z) z^{−k} dθ/2π. Here the measure is Lebesgue (all δ = 0), and P is rational in z with poles ±ia and ±i/a, where a = √(1+β²) − β and β = E_s/A. Deep saturation pushes a → 1.

Rule: α = (0 repeated k times, ia, −ia), which gives **n = k+3 nodes, exact**.

Results from `em_saturable_harmonics_example.jl` (`fig_B_harmonics.png`):

| A/E_s | pole \|ia\| | rational error, n = k+3 (k = 1,3,5,7) | FFT samples M for 1e-12 |
|---|---|---|---|
| 1 | 0.414 | ≤ 5e-14 | 64 |
| 10 | 0.905 | ≤ 1e-14 | 512 |
| 100 | 0.990 | ≤ 8e-14 | 4096 |
| 1000 | 0.999 | ≤ 1.7e-13 | 32768 |

Caveat: one FFT gives **all** harmonics at once, while each rational rule targets one k (different α's, so different nodes). The rational rule wins when only a few harmonics are needed (SHG/THG read-out, a truncated harmonic-balance basis) and saturation is deep. For a general multi-harmonic E(t), the poles are the roots of the polynomial z^{2K}(1 + E(z)²/E_s²), so you recompute them (companion-matrix eigenvalues)  at each harmonic-balance iteration. The spectrum panel shows why the FFT struggles: |c_k| barely decays when a ≈ 1.


## 5. Where this plugs into a nonlinear-metalens FDTD solver

1. **Conformal/subcell hot-spot fields (Example A).** Staircased FDTD gets near-field enhancement at sharp pillar tips and nanogaps wrong, and that enhancement controls χ(2)/χ(3) generation. Map the cell around the feature conformally to the disk and use the rational Szegő rule (Poisson measure at the observation point, α at the reflected source/feature poles). This gives the quasi-static local field to machine precision with ~4–10 evaluations per point. Use it to calibrate subpixel ε-averaging and nonlinear source terms near boundaries, or to build a Dirichlet-to-field map inside a source-free subcell from FDTD samples on a contour. For a domain whose Riemann map isn't rational, put the map's numerical poles (from AAA or Padé) into the α list.
2. **Discrete-time spectra (unit circle = DTFT axis, z = e^{iωΔt}).** An FDTD time series has a z-transform H(z) that is rational, with high-Q resonance poles just inside T (quasi-BIC/Mie resonances of the meta-atoms). Band-integrated quantities are integrals on T against the Lebesgue measure: efficiency, Parseval energy ∫\|H\|², and Kramers–Kronig/causality checks. Placing α at the resonance poles (from harminv/Prony/Padé on the same time series) makes these exact with a handful of nodes, where a DFT needs ~1/(1−\|pole\|) samples. This is the same mechanism as Example B.
3. **Harmonic balance / nonlinear ADE post-processing (Example B).** Saturable and other rational nonlinearities give exactly computable harmonic coefficients.
4. **Helmholtz.** Δ + k² is *not* conformally invariant: after mapping, it becomes Δ + k²\|Z'(w)\|². The Poisson-integral shortcut is therefore quasi-static only. What still carries over is using these rules for integrals on T in boundary-integral/Nyström or cylindrical-harmonic (Mie) expansions, with α at the nearly singular source images. In that setting the measure is Lebesgue or a known rational weight, and the δ's must be computed. For a general measure this needs a rational Levinson/moment step that is **not** implemented here.

**Not implemented / limits**

- Rational Schur parameters are only implemented for the Lebesgue and Poisson measures, plus user-supplied ones (as in Table 2). A general μ needs the recurrence [S15] (6.1)–(6.2) from moments.
- Dense `eigen` is used. Above roughly n = 500, switch to unitary-Hessenberg/CMV structured solvers.


**Note on Example B numbers.** The Julia reference uses a direct 2²¹-point DFT sum, not an FFT. Its round-off (~1e-13 relative to |c₁|) is what bounds the "rational error" column; the rational rule itself is exact.
