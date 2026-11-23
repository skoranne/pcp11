# ============================================================================
# RedwoodXLS / hw.jl
# Author : Sandeep Koranne (C) 2026.
# Purpose: Cycle-accurate machine model of the REDWOOD tile accelerator
#          (Redwood Nano = 2x2 tile fabric). Pure throughput/cycle models for
#          each REDWOOD back-end unit, faithful to the paper's own roofline
#          (Sec. IV.A and TABLE II). These are the "hardware op" costs the
#          normal-Julia datapath (datapath.jl) is scheduled against, and the
#          auto-inference step maps operators onto these units.
#
#   CMXM  matrix engine : 64 INT8 MAC lanes / tile      -> 4*64  = 256 MACs/cycle
#   CVXM  vector engine : 512-bit SIMD                  -> 32 BF16 / 16 INT32 lanes
#   CMEM  core memory   : 512 KB scratchpad / tile
#   DMA   edge / GDMA   : 128-bit AXI; sustained DRAM BW 14.04 GB/s
#
# Throughput identities (paper, 250 MHz, 4 tiles):
#   P_GEMV  = 4 * 64 * 250e6 * 2 = 128 Gop/s   (mul+acc counted as 2 ops)
#   P_SIMD  = 32 * 250e6          =   8 Gop/s   (BF16, 512-bit SIMD)
#   B       = 14.04 GB/s          (sustained DRAM)
# ============================================================================

# ---------------------------------------------------------------------------
# Fabric / tile constants
# ---------------------------------------------------------------------------
struct RedwoodHW
    tiles::Int          # 2x2 = 4 compute tiles
    cmxm_macs::Int      # 64 INT8 MAC lanes per tile
    cvxm_bf16::Int      # 32 BF16 SIMD lanes / cycle (512-bit / 16)
    cvxm_int32::Int     # 16 INT32 SIMD lanes / cycle (512-bit / 32)
    cmem_bytes::Int     # 512 KB scratchpad per tile
    axi_bits::Int       # 128-bit external AXI4 (per DMA engine)
    freq_hz::Float64    # logic clock
    dram_bw::Float64    # sustained DRAM bytes/sec

    function RedwoodHW(tiles=4, cmxm_macs=64, cvxm_bf16=32, cvxm_int32=16,
                       cmem_bytes=512*1024, axi_bits=128,
                       freq_hz=250e6, dram_bw=14.04e9)
        new(tiles, cmxm_macs, cvxm_bf16, cvxm_int32,
            cmem_bytes, axi_bits, freq_hz, dram_bw)
    end
end

# ---- fabric-wide throughput (ops per cycle) ----
cmxm_macs_per_cycle(h::RedwoodHW) = h.tiles * h.cmxm_macs      # 256 MACs/cyc
cvxm_bf16_per_cycle(h::RedwoodHW) = h.cvxm_bf16                # 32 lanes/cyc
cvxm_int32_per_cycle(h::RedwoodHW)= h.cvxm_int32               # 16 lanes/cyc
dram_bytes_per_cycle(h::RedwoodHW) = max(1, Int(round(h.dram_bw / h.freq_hz)))  # ~56 B/cyc

# ---------------------------------------------------------------------------
# Cycle models (fabric-wide; stages pipelined sequentially as in the paper:
# memory and compute may overlap WITHIN a stage, but no work hides across
# stage boundaries).  Every cost is an integer cycle count.
# ---------------------------------------------------------------------------

# GEMM  C[M,N] = A[M,K] * B[K,N]   -> M*N*K MACs (each MAC = mul+acc).
cmxm_gemm_cycles(h::RedwoodHW, M, N, K) = cld(M * N * K, cmxm_macs_per_cycle(h))

# GEMV  y[N] = A[N,K] * x[K]       -> N*K MACs.
cmxm_gemv_cycles(h::RedwoodHW, N, K)    = cld(N * K, cmxm_macs_per_cycle(h))

# elementwise over n elements (BF16 SIMD: add/mul/act/scale)
cvxm_elem_cycles(h::RedwoodHW, n)       = cld(n, cvxm_bf16_per_cycle(h))

# reduction (sum/max) across n: SIMD tree, ~one lane-op/cycle + log2 tree depth
cvxm_reduce_cycles(h::RedwoodHW, n)     = cld(n, cvxm_bf16_per_cycle(h)) +
                                          (n > 1 ? cld(Int(log2(max(2, cvxm_bf16_per_cycle(h)))), 1) : 0)

# softmax over n: 2*max + 2*sum + n exp  ~= 3n element-ops on the SIMD lanes
cvxm_softmax_cycles(h::RedwoodHW, n)    = cld(3 * n, cvxm_bf16_per_cycle(h))

# layernorm over n: mean + var + normalize  ~= 3n element-ops
cvxm_layernorm_cycles(h::RedwoodHW, n)  = cld(3 * n, cvxm_bf16_per_cycle(h))

# DMA: move nbytes across the external AXI / DRAM path (memory-bound stage).
dma_cycles(h::RedwoodHW, nbytes)        = cld(nbytes, dram_bytes_per_cycle(h))

# ---------------------------------------------------------------------------
# Byte accounting (DRAM traffic = operand reads + result write).
#   act bits  : activation width (16 = BF16)
#   w   bits  : weight width   ( 8 = INT8, the CMXM is an INT8-MAC array)
# ---------------------------------------------------------------------------
tensor_bytes(bits, dims::NTuple) = prod(dims) * bits

# GEMM A[M,K](act) * B[K,N](w) -> C[M,N](act)
gemm_bytes(act_bits, w_bits, M, N, K) =
    M * K * act_bits + K * N * w_bits + M * N * act_bits

# GEMV A[N,K](w) * x[K](act) -> y[N](act)   (weights dominate)
gemv_bytes(act_bits, w_bits, N, K) =
    N * K * w_bits + K * act_bits + N * act_bits

# elementwise over n elements (read n, write n)
elem_bytes(bits, n)      = 2 * n * bits
# reduction over n (read n, write n/group ~ n)
reduce_bytes(bits, n)    = 2 * n * bits
# softmax / layernorm (few passes over n)
softmax_bytes(bits, n)   = 4 * n * bits
layernorm_bytes(bits, n) = 4 * n * bits
