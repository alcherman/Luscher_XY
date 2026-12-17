import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 15, "axes.linewidth": 1.3})
INK, RED, DIS, GRN, PUR = "#16191d", "#c8242b", "#66727f", "#2e8b57", "#7b4ea3"
def base(title, yt, yb, bc):
    fig, ax = plt.subplots(figsize=(8.2, 6.6))
    ax.set_xlim(0, 1); ax.set_ylim(yb, yt)
    ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"]); ax.set_yticks([bc, 0, -bc]); ax.set_yticklabels([r"$\beta_c$", "0", r"$-\beta_c$"])
    ax.set_xlabel(r"constraint width $\epsilon/\pi$"); ax.set_ylabel(r"coupling $\beta = 1/T$")
    ax.axhline(0, color=RED, lw=1); ax.text(0.015, 0.03*(yt - yb)/3, "INFINITE TEMPERATURE", color=RED, fontsize=8.5, family="sans-serif")
    ax.axvline(0.5, color=INK, lw=1.1, ls=(0, (4, 5))); ax.text(0.25, yt - 0.09*(yt - yb), "no vortices", ha="center", fontsize=14)
    ax.set_title(title, loc="left", fontsize=17, fontweight="bold", pad=12)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    return fig, ax
def smooth(pts, n=200):
    p = np.array(pts, float); t = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    from scipy.interpolate import PchipInterpolator as P
    tt = np.linspace(0, t[-1], n); return np.c_[P(t, p[:, 0])(tt), P(t, p[:, 1])(tt)]

# ---------- D >= 3 ----------
BLU = "#1593d1"
yt, yb, bc = 0.85, -2.2, 0.45
fig, ax = base(r"$D \geq 3$", yt, yb, bc)
T1, T2, T3, T4 = (0.78, -0.10), (0.83, -0.55), (0.57, -0.62), (0.90, -0.63)
up = smooth([(1, bc), (0.92, 0.30), (0.80, 0.0), T1])                              # the line of the Letter
bl = np.array([(0.5 + 0.045/abs(b), b) for b in np.linspace(T3[1], yb, 80)])       # hugging pi/2
mid = smooth([T1, (0.70, -0.24), (0.63, -0.42), T3])
gd = smooth([T1, (0.815, -0.25), T2]); da = smooth([T2, (0.865, -0.61), T4]); dn = smooth([T4, (0.95, -0.55), (1, -bc)])
ne = smooth([T4, (0.94, -0.95), (0.962, -1.5), (0.972, yb)])
ga = np.array([(0.5 + 0.215/abs(b)**1.05, b) for b in np.linspace(T2[1] - 0.1, yb, 80)]); ga = np.vstack([smooth([T2, tuple(ga[0])], 20), ga])
lf = np.array([(e, -0.17/e**2) for e in np.linspace(0.279, 0.5, 60)]); lf = np.vstack([lf, smooth([tuple(lf[-1]), T3], 20)])
P = lambda *c: np.vstack(c)
ax.fill(*P([(0, yt), (1, yt)], up, mid, lf[::-1], [(0, yb), (0, yt)]).T, color=RED, alpha=.10, lw=0)
ax.fill(*P(up, gd, da, dn).T, color=DIS, alpha=.17, lw=0)
ax.fill(*P(mid, bl, ga[::-1], gd[::-1]).T, color=GRN, alpha=.17, lw=0)
ax.fill(*P(lf, bl, [(0, yb)]).T, color=PUR, alpha=.15, lw=0)
ax.fill(*P(da, ne, ga[::-1]).T, color=PUR, alpha=.15, lw=0)
ax.fill(*P(dn, [(1, yb)], ne[::-1]).T, color=BLU, alpha=.20, lw=0)
for c, col in ((P(up, mid, bl), INK), (gd, GRN), (da, PUR), (dn, BLU), (ne, BLU), (ga, PUR), (lf, PUR)): ax.plot(*c.T, color=col, lw=2.6 if col == INK else 2, ls="-" if col == INK else (0, (6, 4)))
ax.plot([1, 1], [bc, yt], color=RED, lw=7, solid_capstyle="round", clip_on=False); ax.plot([1, 1], [-bc, bc], color=DIS, lw=7, solid_capstyle="round", clip_on=False); ax.plot([1, 1], [yb, -bc], color=BLU, lw=7, solid_capstyle="round", clip_on=False)
for p in ((1, bc), (1, -bc)): ax.plot(*p, "o", color=INK, ms=10, mec="w", mew=2, clip_on=False, zorder=6)
ax.plot(0.80, 0, "D", color=INK, ms=9, mec="w", mew=1.6, zorder=6); ax.text(0.79, 0.07, r"$\epsilon_c$", ha="right", fontsize=17)
for p in (T1, T2, T3, T4): ax.plot(*p, "o", color="w", ms=7, mec=INK, mew=1.6, zorder=6)
ax.text(0.33, 0.40, "ordered", color=RED, fontsize=23, ha="center"); ax.text(0.33, 0.22, "spins aligned", color=RED, fontsize=13, ha="center")
ax.text(0.895, -0.14, "disordered", color=DIS, fontsize=17, ha="center")
ax.text(0.685, -0.62, "axes ordered,\narrows random", color=GRN, fontsize=15, ha="center", linespacing=1.1)
ax.text(0.80, -1.55, "one sublattice\nfrozen", color=PUR, fontsize=16, ha="center", linespacing=1.1)
ax.text(0.20, -1.75, "one sublattice\nfrozen", color=PUR, fontsize=15, ha="center", linespacing=1.1)
ax.annotate("Néel\nantiferromagnet", xy=(0.975, -1.25), xytext=(0.87, -0.98), fontsize=12.5, color=BLU, ha="center", linespacing=1.05, arrowprops=dict(arrowstyle="->", color=BLU, lw=1.2))
ax.annotate(r"line reaches $\pi/2$" "\n" r"only at $\beta=-\infty$", xy=(0.523, -1.95), xytext=(0.30, -0.62), fontsize=12.5, ha="center", arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
ax.text(1.0, yt + 0.06, r"$\epsilon=\pi$: ordinary XY", ha="right", fontsize=12.5, color=INK)
fig.savefig("cartoon_phase_diagram_D3plus.png", dpi=170, bbox_inches="tight"); fig.savefig("cartoon_phase_diagram_D3plus.svg", bbox_inches="tight"); plt.close(fig)

# ---------- D = 2: only what is established; the rest is marked open ----------
yt, yb, bc = 1.6, -3.2, 1.12
fig, ax = base(r"$D = 2$", yt, yb, bc); bs = -0.55
up = smooth([(1, bc), (0.85, 0.98), (0.70, 0.72), (0.56, 0.0), (0.5, bs)])
dn = np.array([(0.5, bs), (0.5, yb)]); lo = smooth([(0.5, -0.95), (0.62, -0.85), (0.80, -1.05), (1, -bc)])
ax.fill(*P([(0, yt), (1, yt)], up, dn, [(0, yb)]).T, color=RED, alpha=.10, lw=0)
ax.fill(*P(up, [(0.5, -0.95)], lo).T, color=DIS, alpha=.17, lw=0)
ax.fill(*P(lo, [(1, yb), (0.5, yb), (0.5, -0.95)]).T, color=DIS, alpha=.06, lw=0, hatch="///", ec="#b9bfc6")
ax.plot(*up.T, color=INK, lw=2.6); ax.plot(*dn.T, color=INK, lw=2.6, ls=(0, (6, 4))); ax.plot(*lo.T, color=DIS, lw=2, ls=(0, (6, 4)))
ax.plot([1, 1], [bc, yt], color=RED, lw=7, solid_capstyle="round", clip_on=False); ax.plot([1, 1], [-bc, bc], color=DIS, lw=7, solid_capstyle="round", clip_on=False); ax.plot([1, 1], [yb, -bc], color=RED, lw=7, solid_capstyle="round", clip_on=False)
for p in ((1, bc), (1, -bc)): ax.plot(*p, "o", color=INK, ms=10, mec="w", mew=2, clip_on=False, zorder=6)
ax.plot(0.56, 0, "D", color=INK, ms=9, mec="w", mew=1.6, zorder=6); ax.text(0.585, 0.08, r"$\epsilon_c$", fontsize=17)
ax.plot(0.5, bs, "o", color="w", ms=8, mec=INK, mew=1.8, zorder=6)
ax.annotate(r"line reaches $\pi/2$ at finite $\beta_*\approx-0.5$" "\n" r"(where $\eta = 1/4$)", xy=(0.495, bs), xytext=(0.235, -1.25), fontsize=12.5, ha="center", arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
ax.text(0.25, 0.55, "gapless", color=RED, fontsize=23, ha="center"); ax.text(0.25, 0.27, r"$c=1$ compact boson", color=RED, fontsize=13, ha="center")
ax.text(0.80, -0.33, "gapped", color=DIS, fontsize=19, ha="center")
ax.text(0.74, -2.15, "?", color=INK, fontsize=54, ha="center"); ax.text(0.74, -2.75, "gapless again, but which\noperators survive is not settled", color=INK, fontsize=11.5, ha="center", linespacing=1.1)
ax.text(0.985, -2.0, r"gapless: XY antiferromagnet", rotation=90, ha="right", va="center", fontsize=11, color=RED)
ax.text(1.0, yt + 0.1, r"$\epsilon=\pi$: ordinary XY", ha="right", fontsize=12.5, color=INK)
fig.savefig("cartoon_phase_diagram_D2.png", dpi=170, bbox_inches="tight"); fig.savefig("cartoon_phase_diagram_D2.svg", bbox_inches="tight")
