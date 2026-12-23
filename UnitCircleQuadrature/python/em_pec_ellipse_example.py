"""
EM example A: quasi-static near field of an elliptical metal (PEC) metalens pillar.

PDE (2D quasi-static / electrostatic limit, cross-section of a nanopillar):

    Laplace(phi) = 0            outside the ellipse Omega (source-free region)
    phi = V0                    on dOmega            (floating conductor)
    phi - phi_inc -> 0          at infinity          (zero net induced charge)

    phi_inc(z) = -E0 Re z  +  (1/2pi) Re[ p / (z - s) ]
                 uniform field    line dipole at s = tip + d  (e.g. a hot-spot /
                 (incident light, nonlinear-polarisation source or a neighbouring
                  quasi-static)    meta-atom's tip at gap d)

Conformal map (Joukowski):  z = Z(w) = w + c/w,  |w| > 1  <->  exterior of an
ellipse with semi-axes 1+c, 1-c.  Then zeta = 1/w maps the exterior to the unit
disk D.  Laplace's equation is conformally invariant, so the scattered potential
phi_sc = phi - phi_inc is the Poisson integral of the boundary data

    G(zeta) = V0 - phi_inc(Z(1/zeta)),   zeta in T,

taken against the POISSON MEASURE at zeta_obs = 1/F(z_obs):

    phi_sc(z_obs) = int_T G dmu_{zeta_obs},  dmu_r = (1-|r|^2)/|zeta-r|^2 dθ/2π.

Why the papers matter here
  * The near-singular Poisson kernel (observation point close to the metal, i.e.
    exactly where nonlinear hot spots live) is treated as the MEASURE, whose
    Schur parameters are known in closed form: delta_1 = -r, delta_k = 0.
  * G is rational in zeta: its poles are 0 (uniform field, Laurent part),
    1/w_+ and conj(w_-) inside D, and their reflections outside, where w_± are
    the roots of w^2 - s w + c = 0.  As the gap d -> 0, |1/w_+| -> 1 and any
    polynomial/trapezoidal rule degrades like |1/w_+|^n.  The rational Szegő rule
    with alpha-cycle (0, 1/w_+, conj(w_-)) is EXACT with n = 4 nodes, for every d.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from unit_circle_quadrature import (szego_rule, rational_szego_rule, rational_szego_rule_batched,
                                    poisson_deltas, apply_rule)

c, E0, p = 0.4, 1.0, 1.0 + 0.0j          # ellipse semi-axes 1.4 x 0.6, x-directed dipole
TIP = 1 + c


def Z(w):
    return w + c / w


def Zinv(z):
    """Exterior branch |w| >= 1 of the inverse Joukowski map."""
    z = np.asarray(z, dtype=complex)
    sq = np.sqrt(z * z - 4 * c)
    w1, w2 = (z + sq) / 2, (z - sq) / 2
    return np.where(np.abs(w1) >= np.abs(w2), w1, w2)


def phi_inc(z, s):
    return -E0 * np.real(z) + np.real(p / (z - s)) / (2 * np.pi)


def setup(d):
    s = TIP + d
    w_pm = np.roots([1, -s, c])
    w_plus = w_pm[np.argmax(np.abs(w_pm))]
    w_minus = w_pm[np.argmin(np.abs(w_pm))]
    alpha_cycle = np.array([0.0, 1 / w_plus, np.conj(w_minus)], dtype=complex)
    # V0 = mean of phi_inc over T (harmonic measure at infinity = Poisson at zeta=0).
    # Computed with the rational rule itself (Lebesgue measure, exact):
    z0, w0 = rational_szego_rule(poisson_deltas(4, 0.0), alpha_cycle, 1.0)
    V0 = apply_rule(lambda zeta: phi_inc(Z(1 / zeta), s), z0, w0).real
    G = lambda zeta: V0 - phi_inc(Z(1 / zeta), s)
    return s, alpha_cycle, V0, G


def reference(G, r, N=2 ** 18):
    t = 2 * np.pi * (np.arange(N) + 0.5) / N
    zeta = np.exp(1j * t)
    P = (1 - abs(r) ** 2) / np.abs(zeta - r) ** 2
    return np.mean(G(zeta) * P)


N_POLY_MAX, N_RAT_MAX = 1000, 200      # dense eig cost; the rational rule is exact from n = 4


def three_methods(G, r, alpha_cycle, n):
    t = 2 * np.pi * (np.arange(n) + 0.5) / n
    zeta = np.exp(1j * t)
    naive = np.mean(G(zeta) * (1 - abs(r) ** 2) / np.abs(zeta - r) ** 2)     # trapezoid on g * kernel
    poly = rat = np.nan
    if n <= N_POLY_MAX:
        z, w = szego_rule(poisson_deltas(n, r), 1.0)                         # Szegő, Poisson measure
        poly = apply_rule(G, z, w)
    if n <= N_RAT_MAX:
        alphas = np.resize(alpha_cycle, n - 1)
        z, w = rational_szego_rule(poisson_deltas(n, r), alphas, 1.0)        # rational Szegő
        rat = apply_rule(G, z, w)
    return naive, poly, rat


if __name__ == "__main__":
    gaps = [0.3, 0.03, 0.003]
    ns = np.unique(np.round(np.logspace(np.log10(3), np.log10(20000), 45)).astype(int))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3), sharey=True)
    print("Example A: PEC ellipse, observation point at the middle of the tip-dipole gap")
    print(f"{'gap d':>7} {'1-|zeta_obs|':>13} {'|1/w+|':>9} {'n for 1e-10: trap':>18} "
          f"{'Szegő':>7} {'rational':>9}   rational err @ n=4")
    for ax, d in zip(axes, gaps):
        s, alpha_cycle, V0, G = setup(d)
        z_obs = TIP + d / 2
        r = 1 / Zinv(z_obs)
        ref = reference(G, r)
        errs = np.array([[abs(m - ref) for m in three_methods(G, r, alpha_cycle, n)] for n in ns])
        errs = np.maximum(errs / abs(ref), 1e-17)
        labels = ["trapezoid on g x Poisson kernel", "Szegő, Poisson measure (all α=0)",
                  "rational Szegő, α-cycle (0, 1/w₊, w̄₋)"]
        for k, (lab, sty) in enumerate(zip(labels, ["r-", "m-", "b-o"])):
            ax.loglog(ns, errs[:, k], sty, ms=3, label=lab)
        need = [ns[np.argmax(errs[:, k] < 1e-10)] if np.any(errs[:, k] < 1e-10) else f">{[ns[-1], N_POLY_MAX, N_RAT_MAX][k]}" for k in range(3)]
        e4 = abs(three_methods(G, r, alpha_cycle, 4)[2] - ref) / abs(ref)
        print(f"{d:7.3f} {1 - abs(r):13.2e} {abs(1 / Zinv(s)):9.5f} {need[0]:>18} {need[1]:>7} {need[2]:>9}   {e4:.1e}")
        ax.set_title(f"gap d = {d}:  1-|ζ_obs| = {1 - abs(r):.1e},  |pole| = {abs(1 / Zinv(s)):.4f}")
        ax.set_xlabel("number of nodes n"); ax.grid(True, which="both", alpha=0.3)
    axes[0].set_ylabel("relative error in φ_sc(z_obs)")
    axes[0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Exterior Dirichlet problem for a floating PEC elliptical pillar + line dipole at gap d")
    fig.tight_layout(); fig.savefig("fig_A_convergence.png", dpi=130)

    # sanity check of the physics + conditioning: phi_total -> V0 as z_obs -> dOmega
    d = 0.03
    s, alpha_cycle, V0, G = setup(d)
    print(f"boundary check (d={d}, V0={V0:.6f}): max |phi_total - V0| at 7 points a distance eps outside dOmega")
    for eps in (1e-2, 1e-4, 1e-6, 1e-8):
        zb = Z(np.exp(1j * np.linspace(0.01, 2 * np.pi, 7)) * (1 + eps))
        tot = []
        for zo in zb:
            r = 1 / Zinv(zo)
            z, w = rational_szego_rule(poisson_deltas(4, r), alpha_cycle, 1.0)
            tot.append(phi_inc(zo, s) + apply_rule(G, z, w).real)
        dev = np.max(np.abs(np.array(tot) - V0))
        print(f"   eps={eps:.0e}:  {dev:.1e}   (dev/eps = {dev / eps:.1f}: the physical normal field, i.e. O(eps) as it must be)")

    # where the nodes go: weight vs position on the physical boundary (n = 24)
    n = 24
    r = 1 / Zinv(TIP + d / 2)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    tt = np.linspace(0, 2 * np.pi, 400)
    ax[0].plot(Z(np.exp(1j * tt)).real, Z(np.exp(1j * tt)).imag, "k-", lw=1)
    for (lab, mk, (z, w)) in [
            ("Szegő, Poisson measure (α=0)", "o", szego_rule(poisson_deltas(n, r), 1.0)),
            ("rational Szegő, α-cycle", "s", rational_szego_rule(poisson_deltas(n, r), np.resize(alpha_cycle, n - 1), 1.0))]:
        zz = Z(1 / z)                       # nodes on the ellipse
        xb = np.angle(1 / z)                # boundary parameter: w = e^{i x}
        ax[0].plot(zz.real, zz.imag, mk, ms=5, mfc="none", label=lab)
        ax[1].semilogy(xb, w, mk, ms=5, mfc="none", label=lab)
    ax[0].plot([s.real], [0], "b*", ms=12, label="dipole"); ax[0].plot([TIP + d / 2], [0], "gx", ms=8, label="z_obs")
    ax[0].set_aspect("equal"); ax[0].set_title(f"nodes on the pillar boundary, n={n}, gap d={d}")
    ax[0].legend(fontsize=7, loc="lower left")
    ax[1].axvline(0, color="b", ls=":", label="tip (facing the dipole)")
    ax[1].set_xlabel("boundary parameter arg w  (w = e^{i x}, z = w + c/w)"); ax[1].set_ylabel("weight")
    ax[1].set_title("weights vs boundary position")
    ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig("fig_A_nodes.png", dpi=130)

    # potential and |E| map from batched 4x4 eigenproblems (one per grid point)
    d = 0.1
    s, alpha_cycle, V0, G = setup(d)
    x = np.linspace(-2.6, 2.6, 521); y = np.linspace(-1.6, 1.6, 321)
    X, Y = np.meshgrid(x, y); Zg = X + 1j * Y
    outside = np.abs(Zinv(Zg)) > 1 + 1e-6
    rr = 1 / Zinv(Zg[outside])
    nodes, weights = rational_szego_rule_batched(-rr[:, None] * np.array([1, 0, 0])[None, :],
                                                 alpha_cycle, 1.0)
    phi = np.full(Zg.shape, V0)
    phi[outside] = phi_inc(Zg[outside], s) + np.sum(weights * G(nodes), axis=1).real
    gy, gx = np.gradient(phi, y, x)
    Emag = np.hypot(gx, gy); Emag[~outside] = np.nan
    near_src = np.abs(Zg - s) < 0.08
    Emag_plot = np.where(near_src, np.nan, Emag)
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
    ax[0].contour(X, Y, np.where(near_src, np.nan, phi), 60, cmap="RdBu_r", linewidths=0.8)
    ax[0].set_title(f"potential φ (PEC pillar, uniform field + dipole at gap d={d})")
    im = ax[1].pcolormesh(X, Y, np.log10(Emag_plot / E0), shading="auto", cmap="inferno", vmin=-1, vmax=1.5)
    plt.colorbar(im, ax=ax[1], label="log10 |E|/E0")
    ax[1].set_title("|E| (field enhancement -> χ(3) hot spot)")
    for a in ax:
        a.plot(Z(np.exp(1j * tt)).real, Z(np.exp(1j * tt)).imag, "w-" if a is ax[1] else "k-", lw=1)
        a.set_aspect("equal")
    fig.tight_layout(); fig.savefig("fig_A_field_map.png", dpi=130)
    print(f"field map: {outside.sum()} points, each a 4-node rational Szegő rule (batched 4x4 eigenproblems)")
