# TODO - 60GHz TSV S-Parameter Validation / Paper

**Status: NOT PUBLICATION READY**  
**Date:** 2026-11-21  
**Repos:** `pcp11` (this repo), `/Users/skoranne/GITHUB/VLSI_LAYOUT`

## Objective
Address review-identified problems for 60 GHz TSV/trace S-parameter validation and regenerate a comprehensive, honest LaTeX paper.

## Completed

### gds2mesh / layoutdb (VLSI_LAYOUT)
- [x] Fix micron/OpenCASCADE scaling: `unit_scale=1e6` default.
- [x] Strict Gmsh exit code; physical-tag element assertions in tests.
- [x] Hierarchy flattening: `ldb_iterate_boxes_flat` C API, Julia `get_boxes_flat`, `flatten=true`.
- [x] Palace physical-surface tagging in 3D extrusion: `absorbing_surfaces`, `pec_volume_names`.
- [x] Polygon-vertex C API scaffold: `ldb_iterate_polygons/flat`, `LdbPoint/LdbPolyElem`, `LdbCell.polys`.
- [x] GDSII BOUNDARY/PATH/BOX XY vertex storage in `gdsii.cpp`.
- [x] Julia polygon wrappers: `PolyElem`, `get_polygons/flat`, `write_geo_2d_polygons`.
- [x] Tests: **34/34 pass**.

**Evidence:** `cd /Users/skoranne/GITHUB/VLSI_LAYOUT/src/gds2mesh && julia --project -e 'push!(LOAD_PATH,"src"); include("src/GDS2Mesh.jl"); using .GDS2Mesh; include("test/runtests.jl")'`  
**Commits:** `03ec55a`, `4982ecf`, `18ca3bc`, `8b9e99e`

### Julia baselines / BEM mitigation (pcp11)
- [x] Corrected analytical 4-port RLC baseline: `CurvilinearTSV/test/tsv_bem_corrected.jl`, `tsv_sparameters_60ghz_corrected.csv`. Passive/reciprocal.
- [x] 2D quasi-static Laplace BEM+MTL extraction: `CurvilinearTSV/test/bem2d_capacitance.jl`. 60GHz `S11=-24.892 dB, S21=-0.042 dB, cross=-86.116 dB` (30 µm, 2-trace cross-section). Rerun 2026-11-22 after fixing skin-effect resistance to `Rs/(2(w+t))`; the earlier `-22.329/-0.501/-85.857` used `Rs*(2/w+2/t)`, 18x too high.
- [x] 2026-11-22 `main.tex` math corrections (jump relations/operators, cylindrical depletion solution and capacitance, Kress weights, Duffy Jacobian, 3D proof sign), author set to Sandeep Koranne, six TikZ/pgfplots figures added; PDF now 14pp. `comparison_report` author also set; its body not reviewed.
- [x] 2026-11-22 BIE formulation verified: `CurvilinearTSV/test/tsv_coupling_benchmark.jl` (2D solver vs closed forms: two-cylinder TSV pair, concentric/eccentric liner, layered coax, lined pair; rel. err 1e-13..1e-16 at N=128; teardrop pair + elliptical trace self-converged). Added missing `src/Geometry/Discretize2D.jl` (`DiscretizedCurve2D`, `discretize`).
- [x] 2026-11-22 Solver wired into package as `CurvilinearTSV.BIE` (`Quadrature`/`Kernels`/`Physics` are aliases); `runtests.jl` now 61/61 incl. closed-form TSV coupling, liner, dielectric interface, K1=-1/2, and cylindrical depletion (Poisson) checks. Run with `julia --project=CurvilinearTSV -e 'using Pkg; Pkg.test()'`. Still never executed: 3D operators, GPU backends; `Structures.jl`/`BoundaryConditions.jl` not included.
- [x] 2026-11-22 Adversarial review of `main.tex`, then rescoped: new title (2D spectral BIE capacitance extractor), abstract/intro cut to what is implemented, non-theorems removed, 12-entry bibliography added (verify volume/page details before submission), limitations section, panel-convergence table; audit material, gds2mesh section and artifact list moved to `comparison_report.tex`. PDFs: main 15pp, report 6pp.
- [x] 2026-11-22 High-frequency inductance: `src/Physics/Inductance.jl` (log capacity, `L'=mu0 eps0 C0^-1`, partial/loop inductance); tests now 70/70. 100-lane HBM-style channel `test/hbm_channel.jl` + `test/hbm_eye.py` (teardrop TSVs/bumps via spectral BIE, rectilinear traces via panel BEM, 8-die stack): TSV 31.5 pH/die, reciprocity 8e-15, passive; eye height/width 0.49/0.70 UI at 6.4 Gb/s and 0.27/0.41 UI at 9.6 Gb/s with 99 aggressors, unequalized. Dimensions assumed; NOT validated. Paper sections 9-10 added.
- [ ] 1M lanes not attempted: dense O(N^3) per frequency (100 lanes: 6 min sweep). Needs windowed/banded coupling (via coupling <1% beyond 165 um, trace <1% beyond 24 um).
- [ ] Palace simple2 diagnosis: S is real and frequency-flat from 1 to 60 GHz (Zin ~200 ohm) -> ports spanning full z are most likely shunted by conductive Si; needs a port that does not touch silicon.
- [ ] Still needed for a TSV S-parameter claim: complex-permittivity (lossy Si) interface solve, depletion coupled into C matrix, via R/L model, 3D for via-to-trace coupling.
- [ ] `tsv_bem_corrected.jl` is not a physical model (series R-L-C open stubs, off-diagonal `1e-6/(jwCm)` fudge, no TSV coupling); its -65/-71 dB cross-coupling is an artifact. Paper now says so.
- [x] 2026-11-22 `tsv_mtl_simple2.jl` was hard-coded to 1 GHz (gives S21=-0.14 dB); set to 60 GHz, numbers below regenerated (previously quoted -4.30/-2.39 not reproducible).
- [x] Simple2 MTL baseline: `CurvilinearTSV/test/tsv_mtl_simple2.jl`. 60GHz `S11=-4.49 dB, S21=-2.27 dB`, passive/reciprocal.

### Palace debugging / evidence (pcp11)
- [x] v2 debug: fixed PEC-on-interface, bottom-gap misclassification. Result invalid: `S11=-7.532e-5 dB, S21=-257.492 dB`, err norm `0.909`.
- [x] v3 edge-port redesign: blocked by Gmsh OCC/MFEM mesh topology (`Invalid mesh topology. Interior triangular face found...`).
- [x] simple2 model built with Si/SiO2/Cu/PEC/absorbing/lumped ports. 1GHz passive/reciprocal: `max|S-S^T|=1.3e-9, sigma_max=0.632`.
- [x] simple2 60GHz convergence sweep: O1 err 0.188; O2 25k err 0.0246; O2 42k err 0.0205; O2+AMR(1) err 0.0188; O2+AMR(2) err 0.0140. S21 stable ~`-30.71 dB`.
- [x] Port redesign attempts: z-restricted trace-to-ground port and stub extension; no valid outer-boundary port faces in corridor after OCC BooleanFragments. Reverted; documented.

**Best Palace evidence:** `CurvilinearTSV/test/postpro_tsv_simple2_amr2/port-S.csv`, `error-indicators.csv`  
`S11=-4.241096582075 dB, S21=-30.71097600287 dB, err norm=0.01397105348127`

### Papers (pcp11)
- [x] Regenerated comprehensive honest papers: `CurvilinearTSV/paper/main.tex/.pdf`, `comparison_report.tex/.pdf`.
- [x] Removed internal MCP/Wolfram references from publication artifacts.
- [x] Included audit, convergence trend, S21 discrepancy analysis, gds2mesh status, reproducibility artifacts.
- [x] Recompiled PDFs (main 15pp, comparison 6pp as of 2026-11-22).

## Unresolved / Blocked

### P0 - Palace validated 60GHz
- [ ] Build boundary-meshing-safe 2-port model with correct trace-to-ground lumped port on same geometry/materials.
- [ ] Achieve err norm `<1e-2` with mesh/order/AMR convergence.
- [ ] Demonstrate passivity, reciprocity, energy/loss sanity at 60GHz.
- [ ] Resolve S21 discrepancy (`-30.71 dB` Palace vs `-2.27 dB` MTL) — currently attributed to port/model mismatch; S21 stable under refinement.
- [ ] Replace/retire invalid v2/v3 evidence in final validated comparison.

**Blocker:** OCC BooleanFragments drop/mis-mesh outer-boundary port-corridor faces; z-restricted port and stub extension produced no valid port surfaces. Needs boundary-meshing-safe CAD/mesh strategy (non-OCC-fragment workflow or manual mesh repair).

### P0 - Defensible 3D BEM/MTL on same validated full-wave geometry
- [ ] Implement defensible 3D BEM/MTL extraction on same geometry/materials/ports as validated Palace model (Maxwell C/R/L, PEEC, or RLGC->MTL->ABCD).
- [ ] Produce 60GHz cross-check table/plots with passivity/reciprocity checks.
- [ ] Include only validated comparison evidence in paper.

**Blocker:** Depends on validated Palace geometry/port definition. 2D quasi-static BEM exists but is not 3D full-wave same-geometry cross-check.

### P0 - Validated 60GHz cross-check
- [ ] Achieve geometry-matched, converged, err<1e-2 Palace-vs-Julia comparison.
- [ ] Add validated comparison evidence to `main.tex` and `comparison_report.tex`.

**Blocker:** Depends on P0 Palace validation + P0 3D BEM/MTL.

### P1 - gds2mesh polygon-vertex preservation complete
- [ ] Add OASIS XY/vertex parsing/storage in `src/db/oasis.cpp`.
- [ ] Complete polygon-preserving 3D extrusion flow (not just 2D polygon writer).
- [ ] Add robust Palace port-surface tagging workflow.
- [ ] Add tests for OASIS polygon round-trip / 3D polygon flow.

**Current state:** C API/Julia/GDSII vertex storage done; 34/34 tests pass; OASIS/full 3D flow incomplete.

## Key Files

### pcp11
- `CurvilinearTSV/paper/main.tex`, `main.pdf` — comprehensive paper (NOT PUBLICATION READY)
- `CurvilinearTSV/paper/comparison_report.tex`, `comparison_report.pdf` — adversarial audit
- `CurvilinearTSV/test/tsv_bem_corrected.jl` — corrected analytical RLC baseline
- `CurvilinearTSV/test/bem2d_capacitance.jl` — 2D Laplace BEM+MTL
- `CurvilinearTSV/test/tsv_mtl_simple2.jl` — simple2 MTL baseline
- `CurvilinearTSV/test/palace_tsv_simple2*.geo/msh/json` — Palace simple2 models
- `CurvilinearTSV/test/postpro_tsv_simple2_amr2/` — best AMR2 Palace result
- `CurvilinearTSV/test/postpro_tsv_2port_v2/` — invalid v2 result
- `CurvilinearTSV/test/tsv_sparameters_60ghz_corrected.csv` — corrected 4-port CSV

### VLSI_LAYOUT
- `src/db/layoutdb.h`, `layoutdb.cpp`, `layoutdb_internal.hpp` — C API, flat/polygon iteration
- `src/db/gdsii.cpp` — GDSII vertex storage
- `src/db/oasis.cpp` — **needs OASIS vertex parsing**
- `src/gds2mesh/src/GDS2Mesh.jl`, `layoutdb.jl`, `mesh2d.jl`, `mesh3d.jl`
- `src/gds2mesh/test/runtests.jl` — 34/34 pass

## Git State
- `pcp11`: main, recent commits through `0b9322f`/`8e2bbf6` (papers, AMR2, BEM, port attempts). Untracked local test artifacts present.
- `VLSI_LAYOUT`: main, `8b9e99e` (polygon C API/tests). Unrelated unstaged Fortran/db files present.

## Reproduction Commands
```bash
# gds2mesh tests
cd /Users/skoranne/GITHUB/VLSI_LAYOUT/src/gds2mesh
julia --project -e 'push!(LOAD_PATH,"src"); include("src/GDS2Mesh.jl"); using .GDS2Mesh; include("test/runtests.jl")'

# corrected analytical baseline
cd /Users/skoranne/GITHUB/pcp11
julia --project=CurvilinearTSV CurvilinearTSV/test/tsv_bem_corrected.jl

# 2D BEM+MTL
julia --project=CurvilinearTSV CurvilinearTSV/test/bem2d_capacitance.jl

# simple2 MTL baseline
julia --project=CurvilinearTSV CurvilinearTSV/test/tsv_mtl_simple2.jl

# compile papers
cd /Users/skoranne/GITHUB/pcp11/CurvilinearTSV/paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error comparison_report.tex
```
