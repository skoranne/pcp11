"""Validate unit_circle_quadrature.py against [S15] Tables 1-3, Ex. 9.2 and [B94] closed forms."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.linalg import expm
from unit_circle_quadrature import (hessenberg, cmv, szego_rule, rational_szego_rule,
                                    mobius_matrix, apply_rule, poisson_deltas,
                                    poisson_polynomial_closed_form,
                                    poisson_equal_pole_closed_form, golub_meurant)

ok = True


def check(name, err, tol):
    global ok
    flag = "PASS" if err < tol else "FAIL"
    ok &= err < tol
    print(f"  [{flag}] {name}: {err:.2e} (tol {tol:.0e})")


def trap(f, N=2 ** 16):
    t = 2 * np.pi * np.arange(N) / N
    return np.exp(1j * t), np.full(N, 1.0 / N)


# --------------------------------------------------------------------------
print("1. Table 1: Rogers-Szegő, n = 15, u = 1")
TABLE1 = {  # q: (theta of first node, its weight, weight at theta = pi)
    0.1: (2.020693660378099e-01, 1.053824229964858e-01, 2.767191258819483e-02),
    0.5: (1.850326604783442e-01, 1.730866443286772e-01, 5.827035590192061e-04),
    0.9: (1.171019738894465e-01, 2.699653291356543e-01, 3.530250294293521e-12),
}
def christoffel_weight(dd, x):
    """lambda = 1/sum_k |phi_k(x)|^2 via the Szegő recurrence ([S15] 2.4, 4.8)."""
    phi, phis, s = 1 + 0j, 1 + 0j, 1.0
    for dk in dd:
        e = np.sqrt(1 - abs(dk) ** 2)
        phi, phis = (x * phi + dk * phis) / e, (np.conj(dk) * x * phi + phis) / e
        s += abs(phi) ** 2
    return 1 / s


for q, (th1, w1, wpi) in TABLE1.items():
    n = 15
    d = np.array([(-1) ** k * q ** (k / 2) for k in range(1, n)], dtype=complex)
    for form in ("hessenberg", "cmv"):
        z, w = szego_rule(d, 1.0, form)
        th = np.angle(z)
        i1 = np.argmin(np.abs(th - th1))
        ipi = np.argmin(np.abs(np.abs(th) - np.pi))
        # the q=0.9 table entries carry ~3e-9 round-off; the moment test below is the real check
        check(f"q={q} {form:10s} node + weight rel.err vs table", max(abs(th[i1] - th1), abs(w[i1] - w1) / w1),
              1e-12 if q < 0.9 else 1e-8)
        # exactness: Rogers-Szegő (wrapped Gaussian) moments int z^k dmu = q^(k^2/2), |k| <= n-1
        mom = max(abs(np.sum(w * z ** k) - q ** (k * k / 2)) for k in range(-(n - 1), n))
        check(f"q={q} {form:10s} exact moments |k|<=14", mom, 1e-13)
        # tiny weights are |eigvec comp|^2: meaningful only to ~1e-16 absolute
        check(f"q={q} {form:10s} weight at pi, ABS err", abs(w[ipi] - wpi), 1e-15)
    cw = christoffel_weight(d, z[ipi])
    check(f"q={q} eigvec weight vs Christoffel 1/sum|phi_k|^2 (rel)", abs(w[ipi] - cw) / cw, 1e-9)
    if q == 0.9:
        print(f"     note: weight at pi = {w[ipi]:.12e} (eig) / {cw:.12e} (Christoffel); "
              f"table prints {wpi:.12e}, i.e. off by {abs(wpi - cw):.1e} absolute (round-off in the table)")

# --------------------------------------------------------------------------
print("2. Tables 2/3/4: rational Szegő, Chebyshev measure (1-cos t)dt/2pi, n = 7")
delta_tab = np.array([6.666666666666666e-01, 5.555555555555556e-01, 2.682926829268292e-01,
                      1.844660194174757e-01, 1.433278418451400e-01, 1.184971098265896e-01,
                      1.017011834319527e-01])
alphas = np.array([1.0 / (k + 1) for k in range(1, 8)])
# Table 3 (v = -1) as printed.  Two angles are printed as pi - theta: the node at
# pi appears as 0, and +-2.05495 as +-1.08664.  The printed rule fails its own
# first-moment check (int z dmu = -1/2); the corrected one passes.
T3_PRINTED = [(0.0, 3.594351732991019e-01), (1.086641439916068, 2.348319150907187e-01),
              (1.169153308542978, 7.385174323898922e-02), (5.136477064591293e-01, 1.159875502074117e-02)]
T3_CORRECTED = [(np.pi, 3.594351732991019e-01), (np.pi - 1.086641439916068, 2.348319150907187e-01),
                (1.169153308542978, 7.385174323898922e-02), (5.136477064591293e-01, 1.159875502074117e-02)]
# Table 4 (v = i) as printed: equals our rule conjugated, with three angles
# again printed as pi - theta.
T4_TH = np.array([-9.852343382366260E-01, -8.551217874454911E-01, -3.467594087977110E-01,
                  2.602181673212490E-01, 6.297216857300113E-01, 1.319929652919720E+00, 1.339860693483318E+00])
T4_W = np.array([5.111787059177298E-02, 2.792640925331908E-01, 5.837499871365035E-03, 3.533166059075208E-01,
                 1.869962102376529E-02, 1.907125846597272E-01, 1.010517254126578E-01])
T4_MIS = np.isin(T4_TH, [1.319929652919720, -8.551217874454911E-01, 2.602181673212490E-01])
T4_TH_CORR = np.where(T4_MIS, np.angle(np.exp(1j * (np.pi - T4_TH))), -T4_TH)


def f91(z):
    return (2 + 7 * z) / (1 - z / 3) + (1 - z) / (3 - z) + z * (1 + 2 * z ** 2) / ((z - 5) * (1 - 6 * z) * (7 - z))


exact91 = -1.385700268332733
n = 7
for u in (1.0, -1.0, 1j, np.exp(0.4j)):      # every u in T gives an exact rule
    for form in ("hessenberg", "cmv"):
        M = hessenberg(delta_tab[:n - 1], u) if form == "hessenberg" else cmv(delta_tab[:n - 1], u)
        V = mobius_matrix(M, alphas)
        uu = np.round(u, 3)
        check(f"u={uu} {form:10s} Möbius matrix unitary", np.abs(V.conj().T @ V - np.eye(n)).max(), 1e-13)
        z, w = rational_szego_rule(delta_tab[:n - 1], alphas, u, form)
        I = apply_rule(f91, z, w)
        check(f"u={uu} {form:10s} integral of (9.1), rel.err", abs(I - exact91) / abs(exact91), 1e-13)

z, w = rational_szego_rule(delta_tab[:n - 1], alphas, 1.0)   # survey's v = -1  <->  our u = +1
th = np.angle(z)
errs = []
for t, wt in T3_CORRECTED:
    i = np.argmin(np.abs(np.abs(th) - t))
    errs.append(max(abs(abs(th[i]) - t), abs(w[i] - wt) / wt))
check("Table 3 (u=+1, angles corrected) nodes+weights", max(errs), 1e-12)
for label, tab in (("printed", T3_PRINTED), ("corrected", T3_CORRECTED)):
    sym = [(t, wt) for t, wt in tab if t not in (0.0, np.pi)]
    zz = np.array([np.exp(1j * t) for t, _ in tab] + [np.exp(-1j * t) for t, _ in sym])
    ww = np.array([wt for _, wt in tab] + [wt for _, wt in sym])
    print(f"     Table 3 {label:9s}: rule applied to (9.1) = {np.sum(ww * f91(zz)).real:+.15f} "
          f"(exact {exact91})")

from scipy.optimize import minimize_scalar


def t4_err(ph):
    z, w = rational_szego_rule(delta_tab[:n - 1], alphas, np.exp(1j * ph))
    o, oc = np.argsort(np.angle(z)), np.argsort(T4_TH_CORR)
    return max(np.abs(np.angle(z)[o] - T4_TH_CORR[oc]).max(), np.abs(w[o] - T4_W[oc]).max())


fit = minimize_scalar(t4_err, bounds=(-1.34, -1.33), method="bounded", options={"xatol": 1e-15})
check(f"Table 4 (corrected) at fitted u=exp({fit.x:.6f} i)", fit.fun, 1e-8)
print(f"     Table 4 printed: rule applied to (9.1) = {np.sum(T4_W * f91(np.exp(1j * T4_TH))):.6f}; "
      f"corrected: {np.sum(T4_W * f91(np.exp(1j * T4_TH_CORR))).real:+.15f} (exact {exact91})")
zf, wf = trap(None)
mu = wf * (1 - zf.real)
check("brute-force check of exact value (9.1)", abs(np.sum(mu * f91(zf)) - exact91), 1e-13)

# polynomial Szegő for the same f: no exactness, slow convergence
print("   (polynomial Szegő rule, same measure, same f, for contrast)")
# Chebyshev polynomial Schur parameters for (1-cos t): delta_k = 1/(k+1) (Simon, OPUC); verify by exactness
for n in (7, 14, 28):
    d = np.array([1.0 / (k + 1) for k in range(1, n)])
    z, w = szego_rule(d, 1.0)
    I_poly = apply_rule(lambda z: z ** (n - 1) + z ** -(n - 1), z, w)
    exact_poly = np.sum(mu * (zf ** (n - 1) + zf ** -(n - 1)))
    print(f"     n={n:2d}: Laurent-exactness err {abs(I_poly - exact_poly):.1e}, "
          f"f(9.1) rel.err {abs(apply_rule(f91, z, w) - exact91) / abs(exact91):.1e}")

# --------------------------------------------------------------------------
print("3. Golub-Meurant: I_n(exp) = e1^T exp(H) e1")
d = np.array([(-1) ** k * 0.5 ** (k / 2) for k in range(1, 15)], dtype=complex)
z, w = szego_rule(d, 1.0)
check("e1^T expm(H) e1 vs sum w exp(z)", abs(golub_meurant(expm, hessenberg(d, 1.0)) - apply_rule(np.exp, z, w)), 1e-13)

# --------------------------------------------------------------------------
print("4. [B94] closed forms for the Poisson measure")
r = 0.6 * np.exp(0.7j)
for n in (5, 9):
    zc, wc = poisson_polynomial_closed_form(n, r, w=1.0)
    # same rule from matrices: the para-orthogonal parameter must match; compare exactness instead
    z, w = szego_rule(poisson_deltas(n, r), 1.0)
    zf, wf = trap(None)
    P = (1 - abs(r) ** 2) / np.abs(zf - r) ** 2
    for k in (-(n - 1), 0, n - 1):
        ex = np.sum(wf * P * zf ** k)
        check(f"n={n} k={k:+d} matrix rule exact", abs(apply_rule(lambda x: x ** k, z, w) - ex), 1e-12)
        check(f"n={n} k={k:+d} closed form (3.8) exact", abs(apply_rule(lambda x: x ** k, zc, wc) - ex), 1e-12)
    # equal poles alpha_k = r: equal weights 1/n
    z, w = rational_szego_rule(poisson_deltas(n, r), np.full(n - 1, r), 1.0)
    check(f"n={n} alpha=r: weights all 1/n", np.abs(w - 1 / n).max(), 1e-12)
    zc2, _ = poisson_equal_pole_closed_form(n, r, 1.0)
    g = lambda x: 1 / (x - 1 / np.conj(r)) ** 2 + 1 / (x - r)   # in L_{-(n-1),n-1}
    ex = np.sum(wf * P * g(zf))
    check(f"n={n} alpha=r: rational exactness (matrix)", abs(apply_rule(g, z, w) - ex), 1e-11)
    check(f"n={n} alpha=r: rational exactness (closed form, 1/n)", abs(np.mean(g(zc2)) - ex), 1e-11)

# --------------------------------------------------------------------------
print("5. [S15] Ex. 9.2: Poisson weight, f = sin(|R|^2), poles at 1/conj(cp)")
r = 0.5 + 0.0j   # the survey does not print r; any r in D works
cr, ct, cp = 0.8 * np.exp(1j * np.pi / 3), 0.8 * np.exp(-1j * np.pi / 3), 1.1j
f92 = lambda z: np.sin(np.abs((z - cr) * (z - ct) / (z - cp)) ** 2)
zf, wf = trap(None, 2 ** 20)
P = (1 - abs(r) ** 2) / np.abs(zf - r) ** 2
ref = np.sum(wf * P * f92(zf))
ns = np.arange(10, 401, 6)
e_poly, e_rat = [], []
for n in ns:
    z, w = szego_rule(poisson_deltas(n, r), 1.0)
    e_poly.append(abs(apply_rule(f92, z, w) - ref) / abs(ref))
    z, w = rational_szego_rule(poisson_deltas(n, r), np.full(n - 1, 1 / np.conj(cp)), 1.0)
    e_rat.append(abs(apply_rule(f92, z, w) - ref) / abs(ref))
print(f"   n=400: polynomial rel.err {e_poly[-1]:.1e}, rational rel.err {e_rat[-1]:.1e}")
check("Ex 9.2 rational reaches <1e-12 by n=400", min(e_rat[-5:]), 1e-12)
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].semilogy(ns, e_poly, "r", label=r"Szegő, all $\alpha_k=0$")
ax[0].semilogy(ns, e_rat, "b", label=r"rational Szegő, $\alpha_k=1/\bar c_p$")
ax[0].set_xlabel("n"); ax[0].set_ylabel("relative error"); ax[0].legend()
ax[0].set_title("Reproduction of [S15] Fig. 3")
z, w = rational_szego_rule(poisson_deltas(400, r), np.full(399, 1 / np.conj(cp)), 1.0)
t = np.linspace(0, 2 * np.pi, 400)
ax[1].plot(np.cos(t), np.sin(t), "b-", lw=0.8); ax[1].plot(z.real, z.imag, "r+", ms=4)
ax[1].set_aspect("equal"); ax[1].set_title("[S15] Fig. 4: 400 nodes cluster near z = i")
fig.tight_layout(); fig.savefig("fig_validation_ex92.png", dpi=130)

print("\nALL PASS" if ok else "\nSOME CHECKS FAILED")
