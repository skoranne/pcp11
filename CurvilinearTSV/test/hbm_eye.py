#!/usr/bin/env python3
"""Eye diagrams and S-parameter plot from hbm_channel.jl output.

Usage: python3 hbm_eye.py <outdir>
The victim lane and all other lanes carry independent random NRZ data at the same rate
(source-synchronous bus). Statistical quantities are from a finite random sequence.
"""
import sys, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
meta = dict(l.strip().split("=") for l in open(f"{out}/meta.txt"))
vic, ns = int(meta["victim"]), int(meta["ns"])
raw = np.loadtxt(f"{out}/H_victim.csv", delimiter=",")
f = raw[:, 0].copy(); f[0] = 0.0
H = raw[:, 1::2] + 1j * raw[:, 2::2]            # nf x ns
nf = len(f); df = f[1] - f[0]
PAD = 16                                         # zero-padding factor -> time step
n_time = 2 * (nf - 1) * PAD
dt = 1.0 / (n_time * df)
t = np.arange(n_time) * dt

def pulse_responses(rate, rise_frac=0.2):
    T = 1.0 / rate; tr = rise_frac * T
    P = T * np.sinc(f * T) * np.sinc(f * tr)     # trapezoidal bit pulse, unit height
    spec = np.zeros((n_time // 2 + 1, ns), complex)
    spec[:nf] = H * P[:, None]
    return np.fft.irfft(spec, n=n_time, axis=0) / dt, T

def eye(rate, nbits=4000, spu=64, ncur=96, seed=1, aggressors=True):
    p, T = pulse_responses(rate)
    # centre the sampling window on the main cursor of the victim
    tpk = t[np.argmax(p[:, vic])]
    tau = (np.arange(2 * spu) / spu - 1.0) * T          # two UI
    m = np.arange(-8, ncur)
    rng = np.random.default_rng(seed)
    Y = np.zeros((nbits, 2 * spu))
    lanes = range(ns) if aggressors else [vic]
    for k in lanes:
        tq = (tpk + m[:, None] * T + tau[None, :]) % (n_time * dt)
        Pk = np.interp(tq.ravel(), t, p[:, k], period=n_time * dt).reshape(tq.shape)   # (cursors, samples)
        b = rng.integers(0, 2, nbits + len(m)).astype(float)
        idx = np.arange(nbits)[:, None] + (len(m) - 1 - np.arange(len(m)))[None, :]    # bit n-m
        Y += b[idx] @ Pk
        if k == vic:
            bv = b[np.arange(nbits) + len(m) - 1 - 8]   # bit whose main cursor sits at tau=0
    return tau / T, Y, bv, T

def metrics(tauUI, Y, bv):
    # vertical opening at the best sampling phase; width at the mid level of that opening
    hi = Y[bv > 0.5]; lo = Y[bv < 0.5]
    open_ = hi.min(axis=0) - lo.max(axis=0)
    j = np.argmax(open_)
    thr = 0.5 * (hi.min(axis=0)[j] + lo.max(axis=0)[j])
    ok = (hi.min(axis=0) > thr) & (lo.max(axis=0) < thr)
    a = j
    while a > 0 and ok[a - 1]: a -= 1
    b = j
    while b < len(ok) - 1 and ok[b + 1]: b += 1
    return open_[j], (tauUI[b] - tauUI[a]), tauUI[j], thr

fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.6), sharey=True)
rows = []
for r, rate in enumerate((6.4e9, 9.6e9)):
    for c, agg in enumerate((False, True)):
        tau, Y, bv, T = eye(rate, aggressors=agg)
        h, w, ph, thr = metrics(tau, Y, bv)
        rows.append((rate / 1e9, agg, h, w))
        ax = axes[r, c]
        tt = np.tile(tau, Y.shape[0]); yy = Y.ravel()
        ax.hist2d(tt, yy, bins=[2 * 64, 220], range=[[-1, 1 - 1 / 64], [-0.15, 1.15]], cmap="inferno",
                  norm=matplotlib.colors.LogNorm(vmin=1))
        ax.set_facecolor("black")
        ax.set_title(f"{rate/1e9:.1f} Gb/s, {'all 99 aggressors' if agg else 'victim only (ISI)'}\n"
                     f"eye height {h:.3f}, width {w:.2f} UI", fontsize=10)
        if r == 1: ax.set_xlabel("time (UI)")
        if c == 0: ax.set_ylabel("RX voltage / TX swing")
fig.tight_layout()
fig.savefig(f"{out}/eye.png", dpi=170)

S = np.genfromtxt(f"{out}/S_victim.csv", delimiter=",", names=True)
fig, ax = plt.subplots(figsize=(6.2, 3.9))
g = S["f_Hz"] / 1e9
ax.plot(g[1:], S["S21_dB"][1:], label="$S_{21}$ through", lw=2)
ax.plot(g[1:], S["S11_dB"][1:], label="$S_{11}$ return", lw=2)
ax.plot(g[1:], S["NEXT_dB"][1:], label="NEXT, adjacent lane", lw=1.5)
ax.plot(g[1:], S["FEXT_dB"][1:], label="FEXT, adjacent lane", lw=1.5)
ax.plot(g[1:], 20 * np.log10(np.abs(H[1:, vic])), "k--", label="$|V_{RX}/V_{TX}|$, 40 $\\Omega$ driver, open RX", lw=1.5)
for x in (3.2, 4.8): ax.axvline(x, color="gray", lw=0.8, ls=":")
ax.set_xlabel("frequency (GHz)"); ax.set_ylabel("dB"); ax.set_ylim(-60, 5); ax.set_xlim(0, g[-1])
ax.grid(alpha=0.3); ax.legend(fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(f"{out}/sparams.png", dpi=170)

with open(f"{out}/eye_metrics.csv", "w") as io:
    io.write("rate_Gbps,aggressors,eye_height,eye_width_UI\n")
    for row in rows:
        io.write("%.1f,%d,%.4f,%.3f\n" % row)
        print("rate %.1f Gb/s  aggressors=%d  eye height %.4f  width %.3f UI" % row)
print("DC gain", abs(H[0, vic]), " dt(ps)", dt * 1e12)
