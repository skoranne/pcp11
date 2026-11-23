# REDWOOD / RedwoodXLS — TODO

JuliaXLS: HLS that turns a **cycle-accurate, normal-Julia REDWOOD-style LLM datapath → XLS/HLO IR → Verilog**.
Reference workload: Gated DeltaNet (GDN) full-training (fwd + bwd) block on the REDWOOD 2×2 tile accelerator.

## Invariants
- Source of truth = plain-Julia cycle-accurate datapath. Auto-infer operators, do SRAM mapping + ILP
  scheduling/mapping, and emit XLS from ordinary Julia code.
- GDN recurrence: `S_t = γ_t·S_{t-1} + β_t·k_t v_tᵀ`; `y_t = S_{t-1}·q_t`; `γ_t = α_t(1−β_t)`; d_q=d_k=d_v=d.
- Fixed d×d state, no growing KV cache.
- Build target PDK **SkyWater130**; REDWOOD 8nm Samsung numbers are projected-ASIC only.
- `Random` not installed → tests use a session-local LCG (no Pkg).
- `normalize=true` L2-normalizes k (`kv = k/(‖k‖+eps)`); `gdn_backward` returns grads w.r.t. **raw** inputs,
  so only `dK` chains through the normalization Jacobian.
- Check in everything in the project before iterating.

## Completed
- `REDWOOD.pdf` → `REDWOOD.txt` (spec incl. TABLE II roofline + Qwen3-0.6B shapes).
- `RedwoodXLS/Project.toml` (uuid `f0c1de1a-4b2f-4f88-9a12-7e3c8d5a6b90`).
- `src/ir.jl` — HLO/XLS IR core (`HloType`, `Builder`, `dot_general`/`custom_call`/`reduce`/`reshape`/`transpose`).
- `src/gdn.jl` — `gdn_forward` (recurrent), `gdn_chunk_forward`, `gdn_backward`. Chunked-vs-recurrent exact (≤1.1e-16);
  all 4 `normalize`×`dS` combos pass FD (max err 7.4e-11).
- `src/hw.jl` — `RedwoodHW` struct + per-unit cycle models + byte accounting (UNCOMMITTED).
- Committed pre-hw.jl work as `c1e607e` on `master` (unpushed); `.DS_Store` → `.gitignore`.

## Next steps

### 1. Validate `src/hw.jl` against REDWOOD TABLE II
- Reconstruct one Qwen3-0.6B decoder-layer operator sequence in Julia:
  norm+QKV-quant → Q/K/V projections → Q/K norm+RoPE+cache → QK+score-scale → softmax+P-quant
  → V-quant+PV → O-proj+residual → MLP-norm+quant → gate/up → SiLU → down+residual.
- Paper shapes: Q:[2048,1024], K/V:[1024,1024], O:[1024,2048], gate/up:[3072,1024], down:[1024,3072].
- Compute per-op `T_cmp`/`T_mem`, `T_i = max(T_cmp, T_mem)`; token time = Σ_i T_i (no cross-operator hiding).
- Confirm ~**1241.4 µs/layer** and **21.73 tok/s** roofline (12.1 measured).
- Commit `hw.jl` after it matches.

### 2. Package entry module
- Create `src/RedwoodXLS.jl` wiring `hw.jl` + `gdn.jl` + `ir.jl` together.

### 3. Cycle-accurate REDWOOD-style LLM datapath (plain Julia)
- GDN attention block first, then full model.
- This is the JuliaXLS source-of-truth input (normal Julia, operator-level, cycle-accurate).

### 4. Datapath builder (HLO)
- `GDNConfig` + fwd/bwd `HloModule` builders: projections → fused `custom_call` tile ops
  `gdn_fwd_step` / `gdn_bwd_step` / `gdn_parallel_fwd` / `gdn_parallel_bwd`.

### 5. Compiler core (the HLS step)
- Auto-infer operators from the normal-Julia datapath.
- SRAM mapping + ILP scheduling/mapping from the datapath bit counts.

### 6. Emitters + reference evaluator
- `emit_hlo` / `emit_xls` + CPU reference evaluator.
- Emit artifacts to `RedwoodXLS/artifacts/` (no `artifacts/` dir yet).

### 7. XLS IR → Verilog
- Emit synthesizable Verilog from the XLS/HLO IR.

### 8. SRAM generation (SkyWater130)
- Size SRAMs from datapath bit counts.
- Generate RTL (Verilog) + LEF + bitcell GDS.
- Layers: `SKY130A.GDS2GEO.tech` / `.diel.tech`.

### 9. Floorplan
- 2×2 tile fabric + SRAMs + I/O ring + power grid → DEF + GDS.
- Reference: `bsc_julia/examples/llm/v3_tdma/` (LLM v3 TDMA AXI, 100% route / 0 DRC).

### 10. Tests + commit
- Fwd/bwd/eval green via JuliaMCP (no `test/` dir yet).
- Commit all new artifacts: `hw.jl`, entry module, datapath, compiler, emitters, tests, `artifacts/`.

## Reference files
- `RedwoodXLS/src/hw.jl` — cycle-accurate machine model (uncommitted).
- `RedwoodXLS/src/gdn.jl` — GDN math (fwd recurrent/chunked + bwd; `dK` chain-rule).
- `RedwoodXLS/src/ir.jl` — HLO/XLS IR core.
- `RedwoodXLS/Project.toml` — package manifest.
- `~/Downloads/REDWOOD.txt` — spec + roofline (source for hw.jl validation).
- `bsc_julia/examples/llm/v3_tdma/` — working OpenROAD Sky130 flow (floorplan/DEF/GDS reference).
- `SKY130A.GDS2GEO.tech` / `.diel.tech` — SkyWater130 metal/diel layers.
- `transformations.jl` — DEF PLACED/orientation ↔ GDS SREF conventions.
- `VLSI_LAYOUT/src/gds2mesh/` — GDS read + mesh flow conventions.
- `CurvilinearTSV/Project.toml` — package layout template to mirror.

## Citations
- GDN — Yang et al., ICLR 2025, arXiv:2412.06464.
- Mamba2 — arXiv:2405.21060.
