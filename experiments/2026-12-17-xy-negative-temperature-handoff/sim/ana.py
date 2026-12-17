import json, collections, numpy as np, sys
R = collections.defaultdict(dict)
for l in open('overnight/results.jsonl'):
    r = json.loads(l); R[(r['kind'], r['D'], r['beta'])][(r['eps'], r['L'], r['seed'])] = r
def table(kind, D, b, f, fmt="%7.3f"):
    d = R[(kind, D, b)]; es = sorted({k[0] for k in d}); Ls = sorted({k[1] for k in d})
    print("# %s D=%d beta=%g   cols: L=%s (seed1 seed2)" % (kind, D, b, Ls))
    for e in es:
        print("%.4f " % e + "  ".join((fmt % f(d[(e, L, 1)]) + fmt % f(d[(e, L, 2)])) if (e, L, 1) in d and (e, L, 2) in d else " "*14 for L in Ls))
U = lambda r: r['m4']/r['m2']**2
if __name__ == "__main__":
    D = int(sys.argv[1])
    for b in [float(x) for x in sys.argv[2:]]:
        table("line", D, b, U)
