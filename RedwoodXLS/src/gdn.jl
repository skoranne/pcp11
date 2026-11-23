# ============================================================================
# RedwoodXLS / gdn.jl
# Author : Sandeep Koranne (C) 2026.
# Purpose: Gated DeltaNet (GDN) math — the "Interaction Agent" / beyond-attention
#          inference core. Canonical, testable reference the XLS/HLO custom-call
#          tile ops must match (CPU reference + finite-difference check in tests).
#
# Model (Yang et al., "Gated Delta Networks: Improving Mamba2 with Delta Rule",
#        ICLR 2025, arXiv:2412.06464) — recurrent (inference) form:
#
#      S_t = gamma_t * S_{t-1} + beta_t * (k_t v_t^T)        [delta-rule write]
#      y_t = S_{t-1} q_t                                       [read-out]
#      gamma_t = alpha_t * (1 - beta_t)                        [Mamba2 decay gate]
#
#   S      : d x d fixed-size recurrent state (replaces the growing KV cache)
#   q,k,v  : d-vectors per step;  alpha (gate) in (0,1];  beta (write) in (0,1)
#
# Training (parallel/chunked) form is algebraically equivalent over a chunk and is
# what a full training accelerator executes (gdn_chunk_forward / gdn_backward).
# ============================================================================

struct GDNConfig
    L::Int          # sequence length
    n_h::Int        # number of heads
    d::Int          # head dim (q=k=v; S is d x d)
    T::Int          # chunk length (parallel / scan tile)
    dtype::DataType
    GDNConfig(L=256, n_h=8, d=64, T=64; dtype=Float32) = new(L, n_h, d, T, dtype)
end

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
const EPS = 1e-6
normalize_rows!(X, eps=EPS) = (for i in axes(X,1); X[i,:] ./= (sqrt(sum(abs2, X[i,:]))+eps); end; X)

# ---------------------------------------------------------------------------
# Forward, recurrent (inference) — canonical reference
#   q,k,v : (L, n_h, d);  beta, alpha : (L, n_h);  S0 : (n_h, d, d)
# ---------------------------------------------------------------------------
function gdn_forward(q, k, v, beta, alpha, S0; normalize=true)
    L, nh, d = size(q)
    Y = similar(q)
    S = copy(S0)
    for h in 1:nh
        Sh = S[h, :, :]
        for t in 1:L
            qv = vec(q[t, h, :]); kv = vec(k[t, h, :]); vv = vec(v[t, h, :])
            normalize && (kv /= (norm(kv) + EPS))
            Y[t, h, :] = Sh * qv                        # (d,d)*(d,) = (d,)
            g = alpha[t, h] * (one(eltype(alpha)) - beta[t, h])
            Sh = g * Sh + beta[t, h] * (kv * vv')       # (d,)*(1,d) = (d,d)
        end
        S[h, :, :] = Sh
    end
    return Y, S
end

# ---------------------------------------------------------------------------
# Forward, chunked / parallel (training) — equivalent to the recurrence.
#   Over a chunk of length Tc with state S0:
#     S_end = Cend*S0 + (K .* w[:,1]) V^T
#     y_t   = P[t](S0 q_t) + ((M o QV') K')[t,:]
#   where P[t] = prod_{i<t} gamma_i (P has length Tc+1, P[Tc+1]=Cend=prod all),
#         M[t,j] = beta_j * P[t]/P[j+1]   (j < t),   w_j = beta_j * Cend/P[j+1].
# ---------------------------------------------------------------------------
function gdn_chunk_forward(q, k, v, beta, alpha, S0; T=64, normalize=true)
    L, nh, d = size(q)
    T = min(T, L)
    Y = similar(q)
    S = copy(S0)
    for h in 1:nh
        Sh = S[h, :, :]
        for t0 in 0:T:(L-1)
            Tc = min(T, L - t0)
            Q = q[t0+1:t0+Tc, h, :]; K = k[t0+1:t0+Tc, h, :]
            V = v[t0+1:t0+Tc, h, :]
            B = beta[t0+1:t0+Tc, h]; A = alpha[t0+1:t0+Tc, h]
            normalize && (K = copy(K); normalize_rows!(K))
            G = A .* (one(eltype(A)) .- B)                # gamma_t
            P = similar(G, Tc+1); P[1] = one(eltype(G))   # P[t] = prod_{i<t} gamma_i
            for i in 2:Tc+1; P[i] = P[i-1] * G[i-1]; end
            Cend = P[Tc+1]
            QV = Q * V'                                   # (QV')[t,j] = q_t . v_j
            M = zeros(Tc, Tc)
            for t in 1:Tc
                for j in 1:t-1
                    M[t, j] = B[j] * P[t] / P[j+1]
                end
            end
            y = ((Sh * Q')') .* reshape(P[1:Tc], (Tc, 1)) .+ (M .* QV) * K    # (Tc, d)
            w = B .* (Cend ./ P[2:Tc+1])                   # w_j = beta_j prod_{i>j} gamma_i
            Sh = Cend * Sh + (K .* w[:, 1])' * V             # S_end = Σ_j w_j k_j v_j^T
            Y[t0+1:t0+Tc, h, :] = y
        end
        S[h, :, :] = Sh
    end
    return Y, S
end

# ---------------------------------------------------------------------------
# Backward — reverse state pass. Analytic grads for the recurrence above.
#   Step-t grads (G_t = dL/dS_t, S_{t-1} known):
#     dQ_t = S_{t-1}^T dy_t
#     dK_t = beta_t (G_t v_t)
#     dV_t = beta_t (G_t^T k_t)
#     dB_t = (k_t^T G_t v_t) - alpha_t sum(G_t .* S_{t-1})
#     dA_t = (1 - beta_t) sum(G_t .* S_{t-1})
#     G_{t-1} = gamma_t G_t + dy_t q_t^T
# ---------------------------------------------------------------------------
function gdn_backward(q, k, v, beta, alpha, S0, dY; normalize=true, dS_final=nothing)
    L, nh, d = size(q)
    dQ = similar(q); dK = similar(k); dV = similar(v)
    dB = similar(beta); dA = similar(alpha)
    dS0 = similar(S0)
    for h in 1:nh
        # ---- forward trajectory S_{t-1} for t=1..L (Ss[1]=S0) ----
        Ss = Matrix{eltype(q)}[zeros(d, d) for _ in 1:L]
        Ss[1] = copy(S0[h, :, :])
        Scur = copy(S0[h, :, :])
        for t in 1:L
            kv = vec(k[t, h, :]); normalize && (kv /= (norm(kv) + EPS))
            vv = vec(v[t, h, :])
            g = alpha[t, h] * (one(eltype(alpha)) - beta[t, h])
            Scur = g * Scur + beta[t, h] * (kv * vv')
            if t < L; Ss[t+1] = Scur; end
        end
        # ---- reverse pass ----
        G = dS_final === nothing ? zeros(eltype(q), d, d) : copy(dS_final[h, :, :])   # G_L
        for t in L:-1:1
            kv = vec(k[t, h, :]); normalize && (kv /= (norm(kv) + EPS))
            vv = vec(v[t, h, :]); qv = vec(q[t, h, :]); dy = vec(dY[t, h, :])
            Sprev = Ss[t]                                          # S_{t-1}
            a = alpha[t, h]; b = beta[t, h]
            g = a * (one(eltype(a)) - b)

            dQ[t, h, :] = Sprev' * dy                 # (d,d)*(d,)
            dL_dkv = b * (G * vv)                     # dL/d(kv_t)  (kv = normalized k used in fwd)
            if normalize
                # chain through kv = k/(||k||+eps):  dL/dk = (dL/dkv)/n - (||k||/n^2) nu (nu^T dL/dkv)
                kraw = vec(k[t, h, :]); nk = norm(kraw)
                nu = nk > zero(nk) ? kraw / nk : zero(kraw)
                n = nk + EPS
                dK[t, h, :] = dL_dkv / n - (nk / n^2) * nu * (nu' * dL_dkv)
            else
                dK[t, h, :] = dL_dkv
            end
            dV[t, h, :] = b * (G' * kv)               # (d,d)*(d,)
            dB[t, h] = (kv' * G * vv) - a * sum(G .* Sprev)
            dA[t, h] = (one(eltype(a)) - b) * sum(G .* Sprev)
            G = g * G + dy * qv'                      # G_{t-1}
        end
        dS0[h, :, :] = G                              # G_0
    end
    return dQ, dK, dV, dB, dA, dS0
end
