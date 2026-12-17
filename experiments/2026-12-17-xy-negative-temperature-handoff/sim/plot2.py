import json, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.integrate import quad; from scipy.optimize import brentq
plt.rcParams.update({"font.size": 11, "font.family": "sans-serif"})
out = "../graphs/"
RED, DIS, BLUE, INK = "#c0392b", "#6b7280", "#2b5fa8", "#222222"
talk = {2: [[0.559,0],[0.58,0.147],[0.60,0.290],[0.62,0.420],[0.64,0.501],[0.66,0.574],[0.68,0.669],[0.70,0.721],[0.72,0.768],[0.74,0.815],[0.76,0.856],[0.78,0.884],[0.80,0.922],[0.82,0.947],[0.84,0.979],[0.86,0.996],[0.88,1.018],[0.90,1.043],[0.92,1.059],[0.94,1.074],[0.96,1.092],[0.98,1.105],[1.00,1.115]],
        3: [[0.801,0],[0.82,0.061],[0.84,0.121],[0.86,0.177],[0.88,0.226],[0.90,0.272],[0.92,0.315],[0.94,0.354],[0.96,0.390],[0.98,0.423],[1.00,0.455]]}
def t(beta, eps):
    w = lambda th: math.exp(beta*math.cos(th))
    return quad(lambda th: w(th)*math.cos(th), 0, eps)[0]/quad(w, 0, eps)[0]
def tree(D, betas):
    pts = []
    for b in betas:
        f = lambda e: (2*D-1)*t(b, e) - 1
        if f(math.pi) < 0 < f(0.05): pts.append([brentq(f, 0.05, math.pi)/math.pi, b])
    return np.array(pts)
if __name__ == "__main__":
    ytop = {2: 1.3, 3: 0.6, 4: 0.45, 5: 0.35, 6: 0.3}
    lines = {}
    for D in (2, 3, 4, 5, 6):
        d = json.load(open("line_D%d.json" % D)); L = d["L"]
        q = np.array([[max(e, 0.5), b] for b, e in d["line"] if e is not None]); lines[D] = q   # no transition is possible below pi/2
        fig, ax = plt.subplots(figsize=(6.4, 5.6)); yb = -4.3; yt = ytop[D]
        # boundary used for shading: talk points for beta > 0 where available, quick scan otherwise
        bd = q[np.argsort(-q[:, 1])]
        if D in talk:
            tk = np.array(talk[D])[::-1]; bd = np.vstack([tk, bd[bd[:, 1] < 0]])
        xs = np.concatenate([[1.0], bd[:, 0], [bd[-1, 0]]]); ys = np.concatenate([[bd[0, 1]], bd[:, 1], [yb]])
        ax.fill_betweenx(ys, xs, 1.0, color=DIS, alpha=0.17, lw=0)
        ax.fill_betweenx(np.concatenate([[yt], ys]), 0.3, np.concatenate([[1.0], xs]), color=RED, alpha=0.075, lw=0)
        tr = tree(D, np.linspace(yt, yb, 140))
        ax.plot(tr[:, 0], tr[:, 1], "--", color=INK, lw=1.4, label="tree-level prediction")
        if D in talk:
            tk = np.array(talk[D]); ax.plot(tk[:, 0], tk[:, 1], "-", color=BLUE, lw=1, alpha=.5)
            ax.plot(tk[1:, 0], tk[1:, 1], "o", color=BLUE, ms=6, mec="w", label="Monte Carlo (from the talk)")
            ax.plot(tk[0, 0], 0, "D", color=BLUE, ms=8, mec="w")
            qq = q[q[:, 1] < 0]
        else:
            qq = q
        ax.plot(qq[:, 0], qq[:, 1], "o", color=BLUE, ms=6, mfc="w", mew=1.6, label="Monte Carlo (quick scan, $L=%d$)" % L)
        ax.axhline(0, color=RED, lw=.8); ax.text(0.305, 0.03*(yt-yb)/5, "infinite temperature", color=RED, fontsize=8, va="bottom")
        ax.axvline(0.5, color=INK, lw=1, ls=":"); ax.text(0.493, yb + 1.6, "no vortices", rotation=90, ha="right", va="center", fontsize=9)
        ax.text(0.40, -2.0, "ordered", color=RED, fontsize=15, ha="center")
        ax.text(0.82, -2.6, "magnetization\nlost", color=DIS, fontsize=14, ha="center")
        ax.set_xlim(0.3, 1.005); ax.set_ylim(yb, yt)
        ax.set_xlabel(r"constraint width $\epsilon/\pi$"); ax.set_ylabel(r"coupling $\beta = 1/T$")
        ax.set_title("D = %d" % D, loc="left", fontweight="bold"); ax.legend(loc="lower right", fontsize=8, frameon=True, framealpha=.9)
        fig.savefig(out + "line_D%d.png" % D, dpi=150, bbox_inches="tight"); plt.close(fig)

    # large D: the plane (a, x) of the talk, a = 2D(1 - eps/pi), x = D beta
    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    AM, XB, XT = 4.0, -3.0, 1.6
    ax.fill([0, 0, AM, AM], [1, XB, XB, 1 - AM], color=DIS, alpha=0.17, lw=0)
    ax.fill([0, 0, AM, AM], [1, XT, XT, 1 - AM], color=RED, alpha=0.075, lw=0)
    ax.plot([0, AM], [1, 1 - AM], "-", color=INK, lw=2, label=r"large $D$:  $x + a = 1$")
    mk = {3: "o", 4: "s", 5: "^", 6: "D"}
    for D in (3, 4, 5, 6):
        q = lines[D]; a = 2*D*(1 - q[:, 0]); x = D*q[:, 1]
        ax.plot(a, x, mk[D], color=BLUE, ms=6, mfc="w", mew=1.5, alpha=.5 + .1*(D-2), label="Monte Carlo, D = %d" % D)
    ax.axhline(0, color=RED, lw=.8); ax.text(AM - .05, 0.04, "infinite temperature", color=RED, fontsize=8)
    ax.set_xlim(AM, 0); ax.set_ylim(XB, XT)
    ax.set_xlabel(r"$a = 2D\,(1-\epsilon/\pi)$      ($\epsilon=\pi$ at the right edge)"); ax.set_ylabel(r"$x = D\beta$")
    ax.text(2.9, 0.8, "ordered", color=RED, fontsize=15, ha="center"); ax.text(0.9, -1.9, "magnetization\nlost", color=DIS, fontsize=13, ha="center")
    ax.set_title("Large D", loc="left", fontweight="bold"); ax.legend(loc="lower left", fontsize=8, framealpha=.9)
    fig.savefig(out + "line_largeD.png", dpi=150, bbox_inches="tight")

