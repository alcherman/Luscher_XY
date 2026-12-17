"""Grid scan of the whole (eps, beta) plane with several starting states, to draw phase boundaries.
Appends to overnight/grid_D{D}.jsonl. Usage: python3 grid.py D [nworkers]"""
import numpy as np, sys, math, json
from multiprocessing import Pool
from scan import lattice
from mixed import run
CFG = {3: ((8, 6000), (16, 6000)), 4: ((6, 5000), (10, 4000)), 2: ((32, 30000), (64, 30000))}
EPS = [round(0.30 + 0.025*k, 4) for k in range(29)]
BETA = [0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.0, -0.05, -0.1, -0.15, -0.2, -0.25, -0.3, -0.4, -0.5, -0.625, -0.75, -0.875, -1.0, -1.25, -1.5, -1.75, -2.0, -2.5]
def jobs(D):
    out = []
    for b in BETA:
        for e in EPS:
            if b > 0 and e < 0.5: continue
            starts = ["A"] if b > 0 else (["A", "F", "N"] if e > 0.5 else ["A", "F"])
            for st in starts:
                for L, sw in CFG[D]: out.append((D, L, sw, e, b, st))
    out.sort(key=lambda j: j[1])
    return out
def work(j):
    D, L, sw, e, b, st = j
    nbr, even = lattice(D, L); N = L**D; rng = np.random.default_rng(5); phi = np.zeros(N); eps = e*math.pi
    if st == "F":      # one sublattice frozen, the other at +-(almost) the largest allowed angle
        for i in range(N):
            if not even[i]: phi[i] = 0.97*eps*(1 if rng.random() < .5 else -1)
    if st == "N":      # axes ordered, arrows random
        for i in range(N):
            r = math.pi if rng.random() < .5 else 0.0
            phi[i] = r if even[i] else r + math.pi/2
    a = run(nbr, even, phi, eps, b, sw, 21)
    return dict(D=D, L=L, eps=e, beta=b, start=st, m2=a[0], q2=a[1], ms2=a[2])
if __name__ == "__main__":
    D = int(sys.argv[1]); nbr, even = lattice(2, 4); run(nbr, even, np.zeros(16), 2.0, -1.0, 8, 1)
    J = jobs(D); print(len(J), flush=True)
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 12) as pool, open("overnight/grid_D%d.jsonl" % D, "w") as f:
        for r in pool.imap_unordered(work, J, chunksize=2):
            f.write(json.dumps(r) + "\n"); f.flush()
    print("ALL DONE", flush=True)
