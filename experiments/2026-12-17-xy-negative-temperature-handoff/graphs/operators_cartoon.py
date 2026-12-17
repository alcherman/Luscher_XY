import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 13})
INK, RED, DIS, GRN, PUR, BLU = "#16191d", "#c8242b", "#66727f", "#2e8b57", "#7b4ea3", "#1593d1"
rng = np.random.default_rng(4); n = 6
X, Y = np.meshgrid(np.arange(n), np.arange(n)); odd = (X + Y) % 2 == 1
def pm():      # random signs, exactly balanced on each sublattice so a small picture is not misleading
    out = np.zeros((n, n))
    for m in (odd, ~odd):
        v = np.array([1.0, -1.0]*(m.sum()//2)); rng.shuffle(v); out[m] = v
    return out
nz = lambda sd: sd*rng.standard_normal((n, n))
eps = 0.62*np.pi; t0 = np.pi/2
phases = [
    ("ordered, aligned", RED, t0 + nz(0.22), (1, 0, 0)),
    ("Néel antiferromagnet", BLU, t0 + np.pi*odd + nz(0.22), (0, 1, 0)),
    ("one sublattice frozen", PUR, t0 + np.where(odd, eps*pm(), 0.0) + nz(0.10), (1, 1, 1)),
    ("axes ordered, arrows random", GRN, np.where(odd, np.pi/2*pm(), np.pi/2*(1 - pm())) + nz(0.10), (0, 0, 1)),
    ("disordered", DIS, rng.uniform(0, 2*np.pi, (n, n)), (0, 0, 0)),
]
rows = [
    (r"$M$", "add up the arrows as they are", lambda p: p),
    (r"$M_s$", "first reverse every arrow on the\nopen-circle sites, then add up", lambda p: p + np.pi*odd),
    (r"$N$", "first double every angle, reverse on\nopen-circle sites, then add up", lambda p: 2*p + np.pi*odd),
]
fig, axs = plt.subplots(3, 5, figsize=(15.5, 10.2)); plt.subplots_adjust(wspace=0.08, hspace=0.20, left=0.17, right=0.99, top=0.90, bottom=0.03)
for c, (name, col, phi, flags) in enumerate(phases):
    for r, (sym, how, f) in enumerate(rows):
        ax = axs[r, c]; a = f(phi); on = bool(flags[r])
        ax.set_facecolor("#ffffff" if not on else matplotlib.colors.to_rgba(col, 0.10))
        for k in range(n): ax.plot([k, k], [0, n - 1], color="#d9dde2", lw=.8, zorder=0); ax.plot([0, n - 1], [k, k], color="#d9dde2", lw=.8, zorder=0)
        ax.quiver(X, Y, np.cos(a), np.sin(a), pivot="mid", scale=1/0.72, scale_units="xy", width=0.014, headwidth=4.2, headlength=4.5, color=col if on else "#8d96a0", zorder=3)
        ax.scatter(X[~odd], Y[~odd], s=16, color=INK, zorder=4); ax.scatter(X[odd], Y[odd], s=18, facecolor="w", edgecolor=INK, lw=1, zorder=4)
        ax.set_xlim(-.7, n - .3); ax.set_ylim(-.7, n - .3); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_color(col if on else "#c5cad0"); s.set_linewidth(2.4 if on else 1)
        ax.set_xlabel(("arrows line up:  %s $\\neq 0$" % sym) if on else ("arrows cancel:  %s $= 0$" % sym), fontsize=13, color=col if on else "#7b838c", labelpad=5)
        if r == 0: ax.set_title(name, color=col, fontsize=16, fontweight="bold", pad=10)
        if c == 0:
            ax.text(-0.86, 0.60, sym, transform=ax.transAxes, fontsize=30, ha="center", va="center")
            ax.text(-0.86, 0.30, how, transform=ax.transAxes, fontsize=10.5, ha="center", va="center", color="#444", linespacing=1.15)
fig.text(0.17, 0.955, "Top row: the spins as they sit on the lattice.  Rows below: the same spins after the stated operation.  A phase has an order where the arrows line up.", fontsize=13, color="#333")
fig.savefig("operators_cartoon.png", dpi=150, bbox_inches="tight"); fig.savefig("operators_cartoon.svg", bbox_inches="tight")
