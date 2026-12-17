import json, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from ana import R
from plot2 import talk, tree, RED, DIS, BLUE, INK
plt.rcParams.update({"font.size": 11, "font.family": "sans-serif"})
out = "../graphs/"; GRN = "#2e8b57"; PUR = "#7b4ea3"
L1 = json.load(open("overnight/lines.json")); MX = json.load(open("overnight/mixed_lines.json"))
lines = {}
for D in (3, 4, 5, 6):
    cut = -0.3 if D == 3 else 0.0
    a = [[b, e, de, q] for b, e, de, q, _ in L1[str(D)] if b >= cut - 1e-9]
    a += [r for r in MX[str(D)] if r[0] < cut - 1e-9]
    lines[D] = np.array(sorted(a, key=lambda r: -r[0]))
# D = 2: where the effective exponent (L = 32 -> 64) passes 1/4; never below pi/2
def eta(d, e, La, Lb): return math.log(d[(e, La, 1)]["m2"]/d[(e, Lb, 1)]["m2"])/math.log(Lb/La)
a = []
for b in (0.4, 0.2, 0.0, -0.1, -0.2, -0.3, -0.5):
    d = R[("line", 2, b)]; es = sorted({k[0] for k in d}); c = []
    for pr in ((16, 32), (32, 64)):
        p = np.polyfit(es, [eta(d, e, *pr) for e in es], 1); c.append((0.25 - p[1])/p[0])
    a.append([b, max(c[1], 0.5), max(abs(c[1] - c[0]), 0.005), 0.0]); print("D=2", b, c)
d = R[("eta", 2, 0.0)]
for b in sorted({k[2] for k in R if k[0] == "eta"}, reverse=True):
    print("eta(pi/2) beta=%g: %.3f" % (b, eta(R[("eta", 2, b)], 0.5, 32, 64)))
    if b <= -0.75: a.append([b, 0.5, 0.0, 0.0])
lines[2] = np.array(a)
json.dump({D: lines[D].tolist() for D in lines}, open("overnight/final_lines.json", "w"))
LREG = {2: 64, 3: 16, 4: 10}
def state(D, r, r2=None):
    if D == 2:
        f = lambda k: r[k]/r2[k] > 0.8 and r[k] > 0.01
        return "af" if f("ms2") else "ord" if f("m2") else "nem" if f("q2") else "dis"
    return "af" if r["ms2"] > 0.02 else "ord" if r["m2"] > 0.02 else "nem" if r["q2"] > 0.02 else "dis"
STY = {"dis": ("x", DIS, "disordered"), "nem": ("s", GRN, "axes ordered, arrows random"), "af": ("^", PUR, "antiferromagnet-like order")}
ytop = {2: 1.3, 3: 0.6, 4: 0.45, 5: 0.35, 6: 0.3}
for D in (2, 3, 4, 5, 6):
    q = lines[D]; fig, ax = plt.subplots(figsize=(6.6, 5.8)); yb = -4.4; yt = ytop[D]
    bd = np.array([[e, b] for b, e, _, _ in q])
    if D in talk: bd = np.vstack([np.array(talk[D])[::-1], bd[bd[:, 1] < 0]])
    bd = bd[bd[:, 1] >= yb]
    xs = np.concatenate([[1.0], bd[:, 0], [bd[-1, 0]]]); ys = np.concatenate([[bd[0, 1]], bd[:, 1], [yb]])
    ax.fill_betweenx(ys, xs, 1.0, color=DIS, alpha=0.15, lw=0)
    ax.fill_betweenx(np.concatenate([[yt], ys]), 0.3, np.concatenate([[1.0], xs]), color=RED, alpha=0.075, lw=0)
    tr = tree(D, np.linspace(yt, yb, 140)); ax.plot(tr[:, 0], tr[:, 1], "--", color=INK, lw=1.3, label="tree-level prediction")
    if D in talk:
        tk = np.array(talk[D]); ax.plot(tk[1:, 0], tk[1:, 1], "o", color=BLUE, ms=5, mec="w", alpha=.6, label="Monte Carlo (talk)")
    ax.errorbar(q[:, 1], q[:, 0], xerr=q[:, 2], fmt="o", color=BLUE, ms=6, mec="w", capsize=2, lw=1.2, label="Monte Carlo, larger boxes (this run)", zorder=5)
    seen = set()
    if D in LREG:
        L = LREG[D]
        for (kind, DD, b), dd in R.items():
            if kind != "region" or DD != D: continue
            for e in sorted({k[0] for k in dd}):
                mxr = lambda LL: {k: max(dd[(e, LL, 1)][k], dd[(e, LL, 2)][k]) for k in ("m2", "ms2", "q2")}   # a run can stay stuck; keep the ordered outcome
                r = mxr(L); st = state(D, r, mxr(L//2) if D == 2 else None)
                if st == "ord": continue
                mk, col, lab = STY[st]; ax.plot(e, b, mk, color=col, ms=7, mfc="none" if mk != "x" else col, mew=1.8, label=None if st in seen else lab); seen.add(st)
    ax.axhline(0, color=RED, lw=.8); ax.text(0.305, 0.04, "infinite temperature", color=RED, fontsize=8, va="bottom")
    ax.axvline(0.5, color=INK, lw=1, ls=":"); ax.text(0.493, -3.0, "no vortices", rotation=90, ha="right", va="center", fontsize=9)
    ax.text(0.40, -1.6, "ordered", color=RED, fontsize=15, ha="center")
    ax.set_xlim(0.3, 1.005); ax.set_ylim(yb, yt)
    ax.set_xlabel(r"constraint width $\epsilon/\pi$"); ax.set_ylabel(r"coupling $\beta = 1/T$")
    ax.set_title("D = %d" % D, loc="left", fontweight="bold"); ax.legend(loc="lower right", fontsize=8, framealpha=.92)
    fig.savefig(out + "line_D%d.png" % D, dpi=150, bbox_inches="tight"); plt.close(fig)
# does the line touch pi/2?  distance from pi/2 against 1/|beta|
fig, ax = plt.subplots(figsize=(6.6, 5.2)); mk = {3: "o", 4: "s", 5: "^", 6: "D"}; col = {3: "#2b5fa8", 4: "#c0392b", 5: "#2e8b57", 6: "#7b4ea3"}
for D in (3, 4, 5, 6):
    q = lines[D]; q = q[q[:, 0] <= -0.5]; x = 1/np.abs(q[:, 0]); y = q[:, 1] - 0.5
    s = np.sum(x*y)/np.sum(x*x); print("D=%d slope*pi = s1 = %.3f" % (D, s*math.pi))
    ax.errorbar(x, y, yerr=q[:, 2], fmt=mk[D], color=col[D], ms=6, mec="w", capsize=2, label="D = %d   (slope %.3f)" % (D, s))
    ax.plot([0, 2.1], [0, 2.1*s], "-", color=col[D], lw=1, alpha=.6)
ax.set_xlim(0, 2.1); ax.set_ylim(0, 0.105); ax.set_xlabel(r"$1/|\beta|$      ($\beta=-\infty$ at the left edge)"); ax.set_ylabel(r"distance of the line from $\pi/2$:   $\epsilon_c/\pi - 1/2$")
ax.set_title("Approach to π/2 at negative β", loc="left", fontweight="bold"); ax.legend(loc="upper left", fontsize=9)
fig.savefig(out + "approach_to_half_pi.png", dpi=150, bbox_inches="tight"); plt.close(fig)
# large D
fig, ax = plt.subplots(figsize=(6.6, 5.8)); AM, XB, XT = 4.0, -3.0, 1.6
ax.fill([0, 0, AM, AM], [1, XB, XB, 1 - AM], color=DIS, alpha=0.15, lw=0); ax.fill([0, 0, AM, AM], [1, XT, XT, 1 - AM], color=RED, alpha=0.075, lw=0)
ax.plot([0, AM], [1, 1 - AM], "-", color=INK, lw=2, label=r"large $D$:  $x + a = 1$")
for D in (3, 4, 5, 6):
    q = lines[D]; ax.plot(2*D*(1 - q[:, 1]), D*q[:, 0], mk[D], color=col[D], ms=6, mec="w", label="Monte Carlo, D = %d" % D)
ax.axhline(0, color=RED, lw=.8); ax.text(AM - .05, 0.04, "infinite temperature", color=RED, fontsize=8)
ax.set_xlim(AM, 0); ax.set_ylim(XB, XT); ax.set_xlabel(r"$a = 2D\,(1-\epsilon/\pi)$      ($\epsilon=\pi$ at the right edge)"); ax.set_ylabel(r"$x = D\beta$")
ax.text(2.9, 0.8, "ordered", color=RED, fontsize=15, ha="center"); ax.text(0.9, -1.9, "magnetization\nlost", color=DIS, fontsize=13, ha="center")
ax.set_title("Large D", loc="left", fontweight="bold"); ax.legend(loc="lower left", fontsize=8, framealpha=.9)
fig.savefig(out + "line_largeD.png", dpi=150, bbox_inches="tight")
