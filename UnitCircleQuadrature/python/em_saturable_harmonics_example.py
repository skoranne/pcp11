"""
EM example B: harmonic content of a saturable nonlinearity (harmonic balance /
nonlinear-metalens post-processing).

Nonlinear polarisation of a saturable medium (saturable absorber, or a saturable
Kerr model used in auxiliary-differential-equation FDTD):

    P(t) = chi * E(t) / (1 + E(t)^2 / Es^2),     E(t) = A cos(theta),  theta = omega t.

Harmonic balance (and every frequency-domain read-out of a time-periodic FDTD
steady state) needs the Fourier coefficients

    c_k = (1/2pi) int P(theta) e^{-i k theta} dtheta  =  int_T P(z) z^{-k} dlambda(z),

an integral on the unit circle against the Lebesgue measure (all delta_k = 0).
With z = e^{i theta}, E = (A/2)(z + 1/z) and P is RATIONAL in z with poles
±i a (inside) and ±i/a (outside), a = sqrt(1+beta^2) - beta, beta = Es/A.
Deep saturation (A >> Es) pushes a -> 1: the integrand becomes nearly singular
on T and the FFT/trapezoidal rule (= the polynomial Szegő rule for Lebesgue)
needs M ~ ln(eps)/ln(a) ~ 28/beta samples for 1e-12.

The rational Szegő rule with alpha = (0 repeated k times, i a, -i a) has
P z^{-k} in its exactness space for n = k + 3 nodes:  exact, for every A/Es.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from unit_circle_quadrature import rational_szego_rule, lebesgue_deltas, apply_rule

chi, Es = 1.0, 1.0


def P_of_z(z, A):
    E = 0.5 * A * (z + 1 / z)
    return chi * E / (1 + (E / Es) ** 2)


def fft_coeffs(A, M):
    th = 2 * np.pi * np.arange(M) / M
    E = A * np.cos(th)
    return np.fft.fft(chi * E / (1 + (E / Es) ** 2)) / M      # c_k = out[k]


def rational_coeff(A, k):
    beta = Es / A
    a = np.sqrt(1 + beta ** 2) - beta
    alphas = np.array([0.0] * k + [1j * a, -1j * a], dtype=complex)
    n = len(alphas) + 1                                          # n = k + 3
    z, w = rational_szego_rule(lebesgue_deltas(n), alphas, 1.0)
    return apply_rule(lambda x: P_of_z(x, A) * x ** (-k), z, w), n


if __name__ == "__main__":
    ratios = [1.0, 10.0, 100.0, 1000.0]
    harmonics = [1, 3, 5, 7]
    REF_M = 2 ** 21
    Ms = 2 ** np.arange(3, 18)
    print("Example B: Fourier coefficients of P = chi E/(1+E^2/Es^2), E = A cos(theta)")
    print(f"{'A/Es':>7} {'pole |ia|':>10} {'k':>3} {'c_k (reference)':>22} "
          f"{'rational err (n=k+3)':>21} {'FFT M for 1e-12':>16}")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
    for A in ratios:
        ref = fft_coeffs(A, REF_M)
        a = np.sqrt(1 + (Es / A) ** 2) - Es / A
        fft_err = {k: [] for k in harmonics}
        for M in Ms:
            cm = fft_coeffs(A, M)
            for k in harmonics:
                fft_err[k].append(abs(cm[k] - ref[k]) / abs(ref[1]))
        for k in harmonics:
            ck, n = rational_coeff(A, k)
            Mneed = next((M for M, e in zip(Ms, fft_err[k]) if e < 1e-12), f">{Ms[-1]}")
            print(f"{A:7.0f} {a:10.6f} {k:3d} {ref[k].real:+22.15e} {abs(ck - ref[k]) / abs(ref[1]):21.1e} {Mneed:>16}")
        axes[0].loglog(Ms, np.maximum(fft_err[3], 1e-17), "-o", ms=3, label=f"FFT, A/Es={A:g}")
    axes[0].axhline(1e-16, color="b", ls="--", label="rational Szegő, n = 6 nodes (all A/Es)")
    axes[0].set_xlabel("FFT samples M"); axes[0].set_ylabel("error in c_3 (relative to |c_1|)")
    axes[0].set_title("3rd-harmonic coefficient of a saturable nonlinearity")
    axes[0].legend(fontsize=8); axes[0].grid(True, which="both", alpha=0.3)
    for A in ratios:
        ref = fft_coeffs(A, REF_M)
        kk = np.arange(1, 40, 2)
        axes[1].semilogy(kk, np.abs(ref[kk]) / abs(ref[1]), "-o", ms=3, label=f"A/Es={A:g}")
    axes[1].set_xlabel("harmonic k"); axes[1].set_ylabel("|c_k| / |c_1|")
    axes[1].set_title("harmonic spectrum (slow decay = poles near T)")
    axes[1].legend(fontsize=8); axes[1].grid(True, which="both", alpha=0.3)
    fig.tight_layout(); fig.savefig("fig_B_harmonics.png", dpi=130)
