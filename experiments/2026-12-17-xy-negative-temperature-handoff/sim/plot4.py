import json, math, sys, collections, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from plot2 import talk, tree
from grid import EPS, BETA, CFG
plt.rcParams.update({"font.size": 11, "font.family": "sans-serif"})
D = int(sys.argv[1]); Ls = [c[0] for c in CFG[D]]
G = collections.defaultdict(dict)
for l in open("overnight/grid_D%d.jsonl" % D):
    r = json.loads(l); G[(r["eps"], r["beta"], r["start"])][r["L"]] = r
def cls(e, b, st):
    g = G.get((e, b, st))
    if not g or len(g) < 2: return None
    a, c = g[Ls[0]], g[Ls[1]]
    o = lambda k: c[k] > 0.01 and c[k]/max(a[k], 1e-12) > 0.5
    return "af" if o("ms2") else "fm" if o("m2") else "nem" if o("q2") else "dis"
# the line where the magnetization is lost, from the dedicated runs (and the talk for beta > 0.2)
fl = json.load(open("overnight/final_lines.json"))[str(D)]
ln = sorted([[b, e, de] for b, e, de, _ in fl] + [[b, e, 0.0] for e, b in talk.get(D, []) if b > 0.2])
lb = np.array([r[0] for r in ln]); le = np.array([r[1] for r in ln])
def ec(b): return 1.01 if b > lb[-1] else float(np.interp(b, lb, le))
NAMES = {"fm": "ordered: spins aligned", "af": "ordered: the two sublattices differ\n(antiferromagnet at ε = π)", "nem": "axes ordered, arrows random", "dis": "disordered"}
COL = {"fm": "#f3c9c4", "af": "#d9c7ea", "nem": "#c5e3cf", "dis": "#e3e5e8"}; ORDER = ["fm", "af", "nem", "dis"]
rows = [0.8, 0.7, 0.6] + BETA
C = {}
for b in rows:
    for e in EPS:
        left = e < ec(b)
        if b > 0.5 or (b > 0 and e < 0.5): C[(e, b)] = "fm" if left else "dis"; continue
        got = [cls(e, b, s) for s in ("A", "F", "N")]; got = [g for g in got if g]
        ok = [g for g in got if (g in ("fm", "af") if left else g != "fm")] if b <= lb[-1] else got   # the dedicated line decides ordered or not
        if not ok: ok = ["fm"] if left else [g for g in got if g not in ("fm",)] or ["dis"]
        if any(g != 'dis' for g in ok): ok = [g for g in ok if g != 'dis']   # a run stuck with domains reads as disordered; keep the ordered outcome
        cnt = collections.Counter(ok); top = cnt.most_common()
        C[(e, b)] = top[0][0] if len(top) == 1 or top[0][1] > top[1][1] else "/".join(sorted(cnt)[:2])
def main(c): return c.split("/")[0]
def edges(v):
    v = np.array(v, float); m = (v[1:] + v[:-1])/2
    return np.concatenate([[v[0] - (m[0] - v[0])], m, [v[-1] + (v[-1] - m[-1])]])
fig, ax = plt.subplots(figsize=(8.2, 6.6))
Z = np.array([[ORDER.index(main(C[(e, b)])) for e in EPS] for b in rows])
ax.pcolormesh(edges(EPS), edges(rows), Z, cmap=ListedColormap([COL[k] for k in ORDER]), vmin=-.5, vmax=3.5, shading="flat", zorder=0)
# boundaries between the other phases: where the class changes along a row or a column
bp = collections.defaultdict(list)
for b in rows:
    for e0, e1 in zip(EPS[:-1], EPS[1:]):
        a, c = main(C[(e0, b)]), main(C[(e1, b)])
        if a != c and not (e0 < ec(b) <= e1): bp[tuple(sorted((a, c)))].append(((e0 + e1)/2, b, (e1 - e0)/2, 0))
for e in EPS:
    for b0, b1 in zip(rows[:-1], rows[1:]):
        a, c = main(C[(e, b0)]), main(C[(e, b1)])
        if a != c and not ((e < ec(b0)) != (e < ec(b1))): bp[tuple(sorted((a, c)))].append((e, (b0 + b1)/2, 0, abs(b0 - b1)/2))
BST = {("dis", "nem"): ("#1f7a3f", "s"), ("af", "nem"): ("#6a3d9a", "^"), ("af", "dis"): ("#555555", "v"), ("af", "fm"): ("#b03a2e", "D")}
for k, pts in bp.items():
    if k not in BST: continue
    p = np.array(pts); col, mk = BST[k]
    ax.errorbar(p[:, 0], p[:, 1], xerr=p[:, 2], yerr=p[:, 3], fmt=mk, color=col, ms=4.5, mfc="w", mew=1.3, lw=.9, zorder=4)
# the main line
tr = tree(D, np.linspace(0.8, -2.5, 120)); ax.plot(tr[:, 0], tr[:, 1], "--", color="#222", lw=1.2, zorder=3)
bb = np.linspace(-2.5, lb[-1], 300); ax.plot([ec(b) for b in bb], bb, "-", color="#2b5fa8", lw=1.6, zorder=5)
q = np.array([r for r in ln if r[0] >= -2.5]); ax.errorbar(q[:, 1], q[:, 0], xerr=q[:, 2], fmt="o", color="#2b5fa8", ms=5.5, mec="w", capsize=2, zorder=6)
ax.axhline(0, color="#c0392b", lw=.9, zorder=2); ax.text(0.305, 0.02, "infinite temperature", color="#c0392b", fontsize=8.5, va="bottom")
ax.axvline(0.5, color="#222", lw=1, ls=":", zorder=2); ax.text(0.493, -2.3, "no vortices to the left", rotation=90, ha="right", va="bottom", fontsize=8.5)
ax.set_xlim(0.3, 1.0); ax.set_ylim(-2.5, 0.8)
ax.set_xlabel(r"constraint width $\epsilon/\pi$"); ax.set_ylabel(r"coupling $\beta = 1/T$")
ax.set_title("D = %d: full phase diagram, both signs of β   (boxes L = %d and %d)" % (D, Ls[0], Ls[1]), loc="left", fontweight="bold", fontsize=11.5)
h = [Patch(fc=COL[k], ec="#888", label=NAMES[k]) for k in ORDER]
h += [Line2D([], [], color="#2b5fa8", marker="o", mec="w", label="magnetization lost (dedicated runs)"), Line2D([], [], color="#222", ls="--", label="tree-level prediction")]
h += [Line2D([], [], color=BST[k][0], marker=BST[k][1], mfc="w", ls="", label=lab) for k, lab in ((("dis", "nem"), "boundary: axes ordered | disordered"), (("af", "nem"), "boundary: axes ordered | sublattices differ"), (("af", "dis"), "boundary: sublattices differ | disordered"), (("af", "fm"), "boundary: aligned | sublattices differ")) if k in bp]
ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8.5, frameon=False)
fig.savefig("../graphs/full_phase_diagram_D%d.png" % D, dpi=150, bbox_inches="tight")
amb = [(k, v) for k, v in C.items() if "/" in v]; print("ambiguous cells:", len(amb), amb[:12])
for k, pts in bp.items(): print(k, len(pts))
