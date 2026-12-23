"""
Szegő and rational Szegő quadrature on the unit circle, computed via eigenproblems.

References
----------
[B94] A. Bultheel, E. Hendriksen, P. González-Vera, O. Njåstad,
      "Quadrature formulas on the unit circle based on rational functions",
      JCAM 50 (1994) 159-170.
[S15] A. Bultheel, M.J. Cantero, R. Cruz-Barroso,
      "Matrix methods for quadrature formulas on the unit circle. A survey",
      JCAM 284 (2015) 78-100.

Conventions (S15)
-----------------
* mu is a probability measure on T = {|z| = 1}; I_mu(f) = int f(e^{it}) dmu(t).
* delta = (delta_1, delta_2, ...) are the (rational) Schur/Verblunsky parameters,
  |delta_k| < 1, eta_k = sqrt(1 - |delta_k|^2), and delta_0 := 1.
* An n-point (rational) Szegő rule uses delta_1..delta_{n-1} and replaces
  delta_n by a free unimodular parameter u.  Every u in T gives a valid rule.
* Rational case: poles alpha_1, alpha_2, ... in the open disk D (alpha_0 := 0).
  The n-point rule is exact on
      L_{-(n-1),n-1} = span{B_{n-1*},...,B_{1*}, 1, B_1,...,B_{n-1}},
  i.e. rational functions whose poles lie in {alpha_k} (inside) and
  {1/conj(alpha_k)} (outside), k = 1..n-1, counted with multiplicity.
  With all alpha_k = 0 this is the Laurent space span{z^-(n-1) .. z^(n-1)}.

Known parameters
----------------
* Lebesgue measure dθ/2π:                       delta_k = 0 for all k, any alphas.
* Poisson measure (1-|r|^2)/|z-r|^2 dθ/2π:      delta_1 = -r, delta_k = 0 (k>=2),
  any alphas ([B94] §3, [S15] Ex. 9.2).  This is the harmonic measure of the
  point r, i.e. integrating boundary data against it SOLVES the Dirichlet
  problem in the disk at r.
"""
from __future__ import annotations

import numpy as np

__all__ = [
    "hessenberg", "hessenberg_batch", "cmv", "szego_rule", "rational_szego_rule", "apply_rule",
    "golub_meurant", "poisson_deltas", "lebesgue_deltas",
    "poisson_polynomial_closed_form", "poisson_equal_pole_closed_form",
    "rational_szego_rule_batched",
]


# ----------------------------------------------------------------------------
# Matrix representations of multiplication by z  ([S15] eqs. 3.1, 3.2)
# ----------------------------------------------------------------------------
def _full_delta(delta, u):
    """Return d with d[0] = 1, d[1..n-1] = delta, d[n] = u."""
    delta = np.asarray(delta, dtype=complex).ravel()
    return np.concatenate(([1.0 + 0j], delta, [complex(u)]))


def hessenberg(delta, u):
    """Unitary truncated Hessenberg matrix H_n^u of size n = len(delta)+1.

    Entries ([S15] 3.1 with delta_n -> u):
        h_ij = -conj(d_j) d_{i+1} prod_{k=j+1}^{i} eta_k   (j < i)
        h_ii = -conj(d_i) d_{i+1}
        h_i,i+1 = eta_{i+1}
    """
    return hessenberg_batch(np.asarray(delta, dtype=complex).ravel()[None, :], u)[0]


def hessenberg_batch(delta_batch, u):
    """Vectorised hessenberg() for delta_batch of shape (B, n-1)."""
    db = np.asarray(delta_batch, dtype=complex)
    B, m = db.shape
    n = m + 1
    d = np.concatenate([np.ones((B, 1), complex), db, np.full((B, 1), complex(u))], axis=1)
    eta = np.sqrt(np.maximum(0.0, 1.0 - np.abs(d) ** 2))
    # prod_{k=j+1}^{i} eta_k = exp(lg[i] - lg[j]),  lg[m] = sum_{k=1}^{m} log eta_k
    # (only eta_1..eta_{n-1} enter; they are > 0 for |delta_k| < 1, floored to keep log finite)
    lg = np.concatenate([np.zeros((B, 1)), np.cumsum(np.log(np.maximum(eta[:, 1:n], 1e-300)), axis=1)], axis=1)  # (B, n)
    i = np.arange(n)[:, None]
    j = np.arange(n)[None, :]
    lower = j <= i
    prod = np.exp(np.where(lower[None], lg[:, :, None] - lg[:, None, :], -np.inf))  # [b, i, j]
    H = -np.conj(d[:, None, :n]) * d[:, 1:n + 1, None] * prod
    H[:, np.arange(n - 1), np.arange(1, n)] = eta[:, 1:n]
    return H


def _givens_block(dk):
    ek = np.sqrt(max(0.0, 1.0 - abs(dk) ** 2))
    return np.array([[-dk, ek], [ek, np.conj(dk)]], dtype=complex)


def cmv(delta, u):
    """Unitary truncated CMV (five-diagonal) matrix C_n^u = C_e C_o ([S15] 3.2)."""
    d = _full_delta(delta, u)
    n = len(d) - 1
    Ce = np.eye(n, dtype=complex)
    Co = np.eye(n, dtype=complex)
    for k in range(1, n + 1):           # block G_{k-1,k} acts on rows/cols k-1, k
        M = Co if k % 2 == 1 else Ce
        G = _givens_block(d[k])
        if k < n:
            M[k - 1:k + 1, k - 1:k + 1] = G
        else:                           # truncation: only the (k-1,k-1) entry survives
            M[k - 1, k - 1] = G[0, 0]   # = -u, unimodular
    return Ce @ Co


# ----------------------------------------------------------------------------
# Quadrature rules
# ----------------------------------------------------------------------------
def _rule_from_unitary(U):
    """Nodes = eigenvalues, weights = |first component|^2 of unit eigenvectors."""
    z, W = np.linalg.eig(U)
    W = W / np.linalg.norm(W, axis=0, keepdims=True)
    w = np.abs(W[0, :]) ** 2
    # project nodes onto T (they are on T up to rounding)
    z = z / np.abs(z)
    order = np.argsort(np.angle(z))
    return z[order], w[order]


def szego_rule(delta, u=1.0, form="hessenberg"):
    """n-point polynomial Szegő rule, n = len(delta)+1 ([S15] Thms 4.6/4.7).

    Exact for Laurent polynomials z^k, |k| <= n-1.
    """
    M = hessenberg(delta, u) if form == "hessenberg" else cmv(delta, u)
    return _rule_from_unitary(M)


def mobius_matrix(M, alphas):
    """Inverse operator Möbius transform  V = N^{-1} (M + A) (I + A^H M)^{-1} N.

    A = diag(alpha_0=0, alpha_1, ..., alpha_{n-1}),  N = diag(sqrt(1-|alpha|^2)).
    Scalar version: z = (h + alpha)/(1 + conj(alpha) h), the inverse of the
    Blaschke factor zeta_alpha(z) = (z - alpha)/(1 - conj(alpha) z).
    Its eigenvalues equal the generalized eigenvalues of the pencil
    (A + M, I + A^H M) of [S15] Thm 7.2.

    Ordering note: with non-commuting A and M, the printed [S15] eq. (7.2)
    ordering is NOT unitary.  This ordering is, to machine precision
    (validate_quadrature.py checks it), so the weights are again
    |first eigenvector component|^2 ([S15] Prop. 8.4).
    """
    n = M.shape[0]
    a = np.concatenate(([0.0 + 0j], np.asarray(alphas, dtype=complex).ravel()))[:n]
    if len(a) < n:
        raise ValueError("need len(alphas) >= n-1")
    A = np.diag(a)
    nu = np.sqrt(1.0 - np.abs(a) ** 2)
    # (M + A)(I + A^H M)^{-1}  ==  solve from the right
    V = np.linalg.solve((np.eye(n) + A.conj().T @ M).T, (M + A).T).T
    return (V / nu[:, None]) * nu[None, :]


def rational_szego_rule(delta, alphas, u=1.0, form="hessenberg"):
    """n-point rational Szegő rule, n = len(delta)+1, poles alphas[0..n-2] in D.

    Exact on L_{-(n-1),n-1}: rational functions with poles in
    {alpha_k} ∪ {1/conj(alpha_k)}, k = 1..n-1  ([S15] Thm 8.2, Cor 8.3).
    Note: `u` here is the parameter that replaces delta_n in the
    Hessenberg/CMV matrix.  [S15] parametrises the PORF phi_n + v phi_n^* by v;
    the two are related by u = (v + delta_n)/(1 + conj(delta_n) v).
    """
    M = hessenberg(delta, u) if form == "hessenberg" else cmv(delta, u)
    return _rule_from_unitary(mobius_matrix(M, alphas))


def rational_szego_rule_batched(delta_batch, alphas, u=1.0):
    """Batched version for many measures sharing the same poles and n.

    delta_batch: array (B, n-1).  Returns nodes (B, n), weights (B, n).
    Used for field maps: one tiny eigenproblem per observation point.
    """
    delta_batch = np.atleast_2d(np.asarray(delta_batch, dtype=complex))
    B, m = delta_batch.shape
    n = m + 1
    Ms = hessenberg_batch(delta_batch, u)
    a = np.concatenate(([0.0 + 0j], np.asarray(alphas, dtype=complex).ravel()))[:n]
    A = np.diag(a)
    nu = np.sqrt(1.0 - np.abs(a) ** 2)
    lhs = np.eye(n)[None] + A.conj().T[None] @ Ms
    # V = (M + A) lhs^{-1}  computed as (lhs^T \ (M + A)^T)^T
    V = np.swapaxes(np.linalg.solve(np.swapaxes(lhs, 1, 2),
                                    np.swapaxes(A[None] + Ms, 1, 2)), 1, 2)
    V = V / nu[None, :, None] * nu[None, None, :]
    z, W = np.linalg.eig(V)
    W = W / np.linalg.norm(W, axis=1, keepdims=True)
    return z / np.abs(z), np.abs(W[:, 0, :]) ** 2


def apply_rule(f, nodes, weights):
    return np.sum(weights * f(nodes), axis=-1)


def golub_meurant(f_matrix, U):
    """I_n(f) = e1^T f(U) e1 for a matrix function f_matrix (e.g. scipy.linalg.expm)."""
    return f_matrix(U)[0, 0]


# ----------------------------------------------------------------------------
# Parameters of explicit measures
# ----------------------------------------------------------------------------
def lebesgue_deltas(n):
    return np.zeros(n - 1, dtype=complex)


def poisson_deltas(n, r):
    d = np.zeros(n - 1, dtype=complex)
    if n >= 2:
        d[0] = -r
    return d


# ----------------------------------------------------------------------------
# Closed forms from [B94] for cross-checks
# ----------------------------------------------------------------------------
def poisson_polynomial_closed_form(n, r, w=1.0):
    """Polynomial Szegő rule for the Poisson measure ([B94] §3, case (3) & eq. 3.8).

    phi_n(z) = z^n - r z^{n-1}; nodes are the zeros of
    N_n(z) = (z - r) z^{n-1} + w (1 - conj(r) z),  weights
    A_j = (1-|r|^2) / (1 - |r|^2 + (n-1)|x_j - r|^2).
    """
    c = np.zeros(n + 1, dtype=complex)  # highest power first
    c[0] = 1.0
    c[1] = -r
    c[-2] += -w * np.conj(r)
    c[-1] += w
    x = np.roots(c)
    A = (1 - abs(r) ** 2) / (1 - abs(r) ** 2 + (n - 1) * np.abs(x - r) ** 2)
    o = np.argsort(np.angle(x))
    return x[o], A[o]


def poisson_equal_pole_closed_form(n, r, what=1.0):
    """All alpha_k = r for the Poisson measure at r ([B94] concluding example):
    nodes x_j = (r - t_j)/(1 - conj(r) t_j) with t_j^n = what, weights 1/n.
    This is the trapezoidal rule pulled back through the disk automorphism
    that sends 0 to r (conformal invariance of harmonic measure)."""
    t = what ** (1.0 / n) * np.exp(2j * np.pi * np.arange(n) / n)
    x = (r - t) / (1 - np.conj(r) * t)
    o = np.argsort(np.angle(x))
    return x[o], np.full(n, 1.0 / n)
