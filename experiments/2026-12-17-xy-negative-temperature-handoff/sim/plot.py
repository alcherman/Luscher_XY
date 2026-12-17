import json, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})
out = "../graphs/"
import os; os.makedirs(out, exist_ok=True)
epsc = {2: 0.565, 3: 0.80, 4: 0.86, 5: 0.89}
panels = [("m2", r"magnetization $\langle|m|^2\rangle$"), ("Qs2", r"staggered $e^{2i\varphi}$ order $\langle|Q_s|^2\rangle$"), ("A", r"sublattice difference $\langle|A|\rangle$")]
for D in (2, 3, 4, 5, 6):
    d = json.load(open("scan_D%d.json" % D)); e = np.array(d["eps_over_pi"]); b = d["beta"]
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.3), sharey=True)
    xe = np.concatenate([e - 0.0125, [e[-1] + 0.0125]]); ye = np.arange(len(b) + 1)
    for ax, (k, title) in zip(axs, panels):
        im = ax.pcolormesh(xe, ye, np.array(d[k]), cmap="viridis", vmin=0, vmax=1, shading="flat")
        ax.axvline(0.5, color="w", ls="--", lw=1)
        ax.axhline(b.index(0.0) + 0.5, color="w", lw=.6, alpha=.6)
        if D in epsc and k == "m2": ax.plot([epsc[D]], [b.index(0.0) + 0.5], "wD", ms=5, mec="k")
        ax.set_title(title, fontsize=9); ax.set_xlabel(r"$\epsilon/\pi$")
        ax.set_yticks(np.arange(len(b)) + 0.5); ax.set_yticklabels(["%g" % x for x in b]); ax.invert_yaxis()
    axs[0].set_ylabel(r"$\beta$"); fig.colorbar(im, ax=axs, fraction=0.025, pad=0.02)
    fig.suptitle(r"$D=%d$,  $L=%d$  (quick scan; dashed line: $\epsilon=\pi/2$)" % (D, d["L"]), fontsize=10, y=1.02)
    fig.savefig(out + "phase_map_D%d.png" % D, dpi=150, bbox_inches="tight"); plt.close(fig)

# large D
fig, ax = plt.subplots(figsize=(6.6, 4.8))
dl = np.linspace(1e-3, math.pi/2, 800)
bN = 2*np.sin(dl)/(1 - np.sin(2*dl)/(2*dl))
x = (math.pi/2 + dl)/math.pi
near = x <= 0.70
ax.fill_between(x[near], 1/dl[near], bN[near], color="0.83", lw=0)
ax.plot(x, bN, "k-", lw=1.4, label=r"N becomes magnetized (continuous); near $\pi/2$: $2D|\beta|(\epsilon-\pi/2)=3$")
ax.plot(x[near], 1/dl[near], "k--", lw=1.2, label=r"magnetization lost (first order): $2D|\beta|(\epsilon-\pi/2)=1$")
el = np.linspace(0.05, 0.5, 300)*math.pi
ax.plot(el/math.pi, 6.832/el**2, "k:", lw=1.5, label=r"sublattices become inequivalent: $2D|\beta|\epsilon^2=6.83$ (small $\epsilon$)")
ax.axvline(0.5, color="0.5", lw=.6, ls="--")
ax.set_yscale("log"); ax.set_ylim(400, 0.5); ax.set_xlim(0, 1)
ax.set_xlabel(r"$\epsilon/\pi$"); ax.set_ylabel(r"$2D\,|\beta|$   ($\beta<0$, more negative downwards)")
ax.text(0.22, 2.2, "F", ha="center", fontsize=13); ax.text(0.22, 3.6, "magnetized", ha="center", fontsize=8)
ax.text(0.33, 110, "S", ha="center", fontsize=13); ax.text(0.33, 190, "magnetized,\nsublattices differ", ha="center", va="center", fontsize=8)
ax.text(0.60, 5.0, "N", ha="center", va="center", fontsize=13)
ax.text(0.83, 110, "S", ha="center", fontsize=13)
ax.text(0.86, 2.0, "not determined", ha="center", fontsize=8, style="italic")
ax.text(0.505, 0.62, r"$\pi/2$", fontsize=8, color="0.3")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.42), fontsize=8, frameon=False)
ax.set_title(r"Large $D$, negative $\beta$.  N: no magnetization, staggered $e^{2i\varphi}$ order (shaded)", fontsize=9)
fig.savefig(out + "phase_map_largeD.png", dpi=150, bbox_inches="tight")
