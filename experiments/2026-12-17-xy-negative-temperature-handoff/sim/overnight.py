"""Larger-box runs of the constrained XY model at beta of both signs. Resumable: results are appended
to overnight/results.jsonl and finished jobs are skipped on restart.
Usage: python3 overnight.py [nworkers] [--test]"""
import numpy as np, sys, math, json, os, time
from multiprocessing import Pool
from numba import njit
from scan import lattice, wrap

@njit(cache=True)
def run(nbr, even, eps, beta, sweeps, therm, seed, nematic_start):
    np.random.seed(seed)
    N, z = nbr.shape
    phi = np.zeros(N)
    if nematic_start:      # even sites 0 or pi, odd sites +-pi/2 at random (allowed only for eps > pi/2)
        for i in range(N):
            r = math.pi if np.random.random() < .5 else 0.0
            phi[i] = r if even[i] else r + math.pi/2
    step = min(1.0, 2.0/max(1.0, abs(beta)))
    acc = np.zeros(8); n = 0; nacc = 0
    for sw in range(sweeps + therm):
        for it in range(N):
            i = np.random.randint(N); old = phi[i]
            if np.random.random() < .5:
                new = old + step*(2*np.random.random() - 1)
            else:
                sx = 0.0; sy = 0.0
                for j in range(z):
                    sx += math.cos(phi[nbr[i, j]]); sy += math.sin(phi[nbr[i, j]])
                new = 2*math.atan2(sy, sx) - old
            ok = True; dE = 0.0
            for j in range(z):
                p = phi[nbr[i, j]]; d = wrap(new - p)
                if abs(d) >= eps:
                    ok = False; break
                dE += -math.cos(d) + math.cos(wrap(old - p))
            if ok and (beta*dE <= 0 or np.random.random() < math.exp(-beta*dE)):
                phi[i] = new; nacc += 1
        if sw >= therm and sw % 5 == 0:
            er = ei = orr = oi = qr = qi = 0.0
            for i in range(N):
                c = math.cos(phi[i]); s = math.sin(phi[i]); c2 = c*c - s*s; s2 = 2*s*c
                if even[i]:
                    er += c; ei += s; qr += c2; qi += s2
                else:
                    orr += c; oi += s; qr -= c2; qi -= s2
            m2 = ((er+orr)**2 + (ei+oi)**2)/N**2; ms2 = ((er-orr)**2 + (ei-oi)**2)/N**2; q2 = (qr*qr + qi*qi)/N**2
            a = ((er*er + ei*ei) - (orr*orr + oi*oi))/(N/2)**2
            acc[0] += m2; acc[1] += m2*m2; acc[2] += ms2; acc[3] += ms2*ms2; acc[4] += q2; acc[5] += q2*q2; acc[6] += abs(a); acc[7] += a*a
            n += 1
    return acc/n, nacc/((sweeps + therm)*N)

SWEEPS = {(2, 16): 150000, (2, 32): 150000, (2, 64): 150000,
          (3, 8): 40000, (3, 12): 40000, (3, 16): 30000, (3, 24): 20000,
          (4, 6): 30000, (4, 8): 20000, (4, 10): 15000, (4, 12): 12000,
          (5, 4): 30000, (5, 6): 15000, (5, 8): 8000,
          (6, 4): 15000, (6, 6): 6000}
COST = lambda D, L: SWEEPS[(D, L)]*L**D*D

def jobs(test=False):
    quick = {D: {b: e for b, e in json.load(open("line_D%d.json" % D))["line"]} for D in (2, 3, 4, 5, 6)}
    pts = []   # (kind, D, eps_over_pi, beta)
    for D in (3, 4, 5, 6):
        for b in (0.2, 0.1, 0.0, -0.1, -0.2, -0.3, -0.5):
            c = quick[D].get(b)
            if c is None: continue
            for e in c + np.linspace(-0.04, 0.04, 11):
                if e <= 1.0: pts.append(("line", D, round(float(e), 5), b))
        for b in (-0.75, -1.0, -1.5, -2.0, -3.0, -4.0, -6.0, -8.0):
            for s in np.linspace(-0.02, 0.30, 12):
                pts.append(("line", D, round(0.5 + float(s)/abs(b)/math.pi, 5), b))
    for D in (3, 4):
        for b in (-0.5, -1.0, -2.0, -4.0):
            for e in (0.55, 0.6, 0.65, 0.7, 0.8, 0.9):
                pts.append(("region", D, e, b))
    for b in (0.0, -0.25, -0.5, -0.75, -1.0, -1.5, -2.0, -3.0, -4.0):
        pts.append(("eta", 2, 0.5, b)); pts.append(("eta", 2, 0.45, b))
    for b in (0.4, 0.2, 0.0, -0.1, -0.2, -0.3, -0.5):
        c = max(quick[2].get(b) or 0.5, 0.5)
        for e in c + np.linspace(-0.04, 0.04, 9):
            pts.append(("line", 2, round(float(e), 5), b))
    for b in (-1.0, -2.0, -4.0):
        for e in (0.52, 0.55, 0.6, 0.7, 0.8, 0.9):
            pts.append(("region", 2, e, b))
    out = []
    for seed in (1, 2):
        batch = []
        for kind, D, e, b in pts:
            for (DD, L) in SWEEPS:
                if DD != D: continue
                if kind == "region" and D == 4 and L == 12: continue
                batch.append(dict(kind=kind, D=D, L=L, eps=e, beta=b, seed=seed))
        batch.sort(key=lambda j: COST(j["D"], j["L"]))
        out += batch
    if test: out = [j for j in out if COST(j["D"], j["L"]) < 2e8][:24]
    return out

def key(j): return "%s|%d|%d|%.5f|%.3f|%d" % (j["kind"], j["D"], j["L"], j["eps"], j["beta"], j["seed"])

_lat = {}
def work(j):
    D, L = j["D"], j["L"]
    if (D, L) not in _lat: _lat[(D, L)] = lattice(D, L)
    nbr, even = _lat[(D, L)]
    sw = SWEEPS[(D, L)] if not j.get("test") else 400
    t = time.time()
    nem = (j["seed"] == 2 and j["eps"] > 0.5)
    acc, ar = run(nbr, even, min(j["eps"]*math.pi, math.pi), j["beta"], sw, sw//2, 1000*j["seed"] + L, nem)
    r = dict(j); r.update(m2=acc[0], m4=acc[1], ms2=acc[2], ms4=acc[3], q2=acc[4], q4=acc[5], absA=acc[6], A2=acc[7], acc=ar, sweeps=sw, secs=round(time.time() - t, 1), start="nematic" if nem else "aligned")
    return r

if __name__ == "__main__":
    test = "--test" in sys.argv
    nw = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 10
    path = "overnight/test.jsonl" if test else "overnight/results.jsonl"
    done = set()
    if os.path.exists(path):
        for line in open(path):
            try: done.add(key(json.loads(line)))
            except Exception: pass
    todo = [j for j in jobs(test) if key(j) not in done]
    if test:
        for j in todo: j["test"] = True
    nbr, even = lattice(2, 4); run(nbr, even, 2.0, -1.0, 10, 5, 1, True)   # compile once
    print("jobs to do:", len(todo), "already done:", len(done), "est. core-hours:", round(sum(COST(j["D"], j["L"]) for j in todo)*1.5*6.5e-8/3600, 1), flush=True)
    with Pool(nw) as pool, open(path, "a") as f:
        for k, r in enumerate(pool.imap_unordered(work, todo, chunksize=1)):
            r.pop("test", None); f.write(json.dumps(r) + "\n"); f.flush()
            if k % 200 == 0: print(time.strftime("%H:%M"), k, "of", len(todo), flush=True)
    print("ALL DONE", flush=True)
