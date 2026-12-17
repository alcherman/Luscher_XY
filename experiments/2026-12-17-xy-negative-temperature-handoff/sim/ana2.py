import json, collections, numpy as np, math
from ana import R, U
LS = {2: [16, 32, 64], 3: [8, 12, 16, 24], 4: [6, 8, 10, 12], 5: [4, 6, 8], 6: [4, 6]}
def bracket(D, b):
    d = R[("line", D, b)]
    if not d: return None
    es = sorted({k[0] for k in d}); Ls = LS[D][-2:]
    ordered = lambda r: U(r) < 1.5
    lo = [e for e in es for L in Ls if (e, L, 2) in d and d[(e, L, 2)]["start"] == "nematic" and ordered(d[(e, L, 2)])]
    if not lo: lo = [e for e in es if all(ordered(d[(e, L, s)]) for L in Ls for s in (1, 2) if (e, L, s) in d)]
    hi = [e for e in es for L in Ls if (e, L, 1) in d and not ordered(d[(e, L, 1)])]
    if not hi or not lo: return (max(lo) if lo else None, min(hi) if hi else None, None, None)
    a, c = max(lo), min(hi)
    if a > c: a, c = c, a
    step = es[1] - es[0]
    # what sits just beyond the line: order parameters at largest L, first eps above c
    e2 = [e for e in es if e >= c]; e2 = e2[min(1, len(e2) - 1)]
    r = d.get((e2, Ls[-1], 2)) or d[(e2, Ls[-1], 1)]
    # jump: does U pass through intermediate values (continuous) or jump (first order)?
    mid = sum(1 for e in es for L in Ls for s in (1, 2) if (e, L, s) in d and 1.15 < U(d[(e, L, s)]) < 1.75)
    return ((a + c)/2, max((c - a)/2, step/2), dict(q2=r["q2"], ms2=r["ms2"], m2=r["m2"]), mid)
if __name__ == "__main__":
    out = {}
    for D in (3, 4, 5, 6):
        out[D] = []
        for b in sorted({k[2] for k in R if k[0] == "line" and k[1] == D}, reverse=True):
            x = bracket(D, b)
            if x is None or x[2] is None: print(D, b, x); continue
            s = (x[0] - 0.5)*math.pi*abs(b)
            print("D=%d beta=%5.2f  eps_c/pi=%.4f +- %.4f   |beta|(eps_c-pi/2)=%.3f   beyond: q2=%.3f ms2=%.3f m2=%.4f  n_mid=%d" % (D, b, x[0], x[1], s, x[2]["q2"], x[2]["ms2"], x[2]["m2"], x[3]))
            out[D].append([b, x[0], x[1], x[2]["q2"], x[3]])
    json.dump(out, open("overnight/lines.json", "w"))
