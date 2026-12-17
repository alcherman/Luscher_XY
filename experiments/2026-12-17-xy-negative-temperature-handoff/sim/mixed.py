"""Locate first-order lines by a coexistence start: half the box aligned, half in the axes-ordered state.
Whichever state is stable takes over. Appends to overnight/mixed.jsonl. Usage: python3 mixed.py [nworkers]"""
import numpy as np, sys, math, json, time
from multiprocessing import Pool
from numba import njit
from scan import lattice, wrap

@njit(cache=True)
def run(nbr, even, phi, eps, beta, sweeps, seed):
    np.random.seed(seed)
    N, z = nbr.shape
    step = min(1.0, 2.0/max(1.0, abs(beta)))
    acc = np.zeros(3); n = 0
    for sw in range(sweeps):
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
                phi[i] = new
        if sw >= (3*sweeps)//4 and sw % 5 == 0:
            cr = ci = qr = qi = sr = si = 0.0
            for i in range(N):
                c = math.cos(phi[i]); s = math.sin(phi[i]); g = 1.0 if even[i] else -1.0
                cr += c; ci += s; qr += g*(c*c - s*s); qi += g*2*s*c; sr += g*c; si += g*s
            acc[0] += (cr*cr + ci*ci)/N**2; acc[1] += (qr*qr + qi*qi)/N**2; acc[2] += (sr*sr + si*si)/N**2; n += 1
    return acc/n

CFG = {3: (16, 12000), 4: (10, 8000), 5: (8, 5000), 6: (6, 3000)}
SPIN = {4: {-0.1: 0.80, -0.2: 0.735, -0.3: 0.67}, 5: {-0.1: 0.81, -0.2: 0.705, -0.3: 0.64}, 6: {-0.1: 0.81, -0.2: 0.675, -0.3: 0.62}}
def jobs():
    out = []
    for D in (4, 5, 6, 3):
        for b in (-0.1, -0.2, -0.3):
            if D == 3: continue
            for e in np.linspace(0.51, SPIN[D][b], 14): out.append((D, round(float(e), 5), b))
        for b in (-0.5, -0.75, -1.0, -2.0, -4.0, -8.0):
            for s in np.linspace(0.01, 0.205, 14): out.append((D, round(0.5 + float(s)/abs(b)/math.pi, 5), b))
    return out
def work(j):
    D, e, b = j; L, sw = CFG[D]
    nbr, even = lattice(D, L); N = L**D
    rng = np.random.default_rng(7); phi = np.zeros(N)
    x = np.arange(N) // L**(D-1)                      # first coordinate
    for i in range(N):
        if x[i] >= L//2:
            edge = (x[i] == L//2 or x[i] == L - 1)
            if even[i]: phi[i] = 0.0 if (edge or rng.random() < .5) else math.pi
            else: phi[i] = math.pi/2 if rng.random() < .5 else -math.pi/2
    a = run(nbr, even, phi, e*math.pi, b, sw, 11)
    return dict(D=D, L=L, eps=e, beta=b, m2=a[0], q2=a[1], ms2=a[2], sweeps=sw)
if __name__ == "__main__":
    nbr, even = lattice(2, 4); run(nbr, even, np.zeros(16), 2.0, -1.0, 8, 1)
    J = jobs(); print(len(J), flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 12) as pool, open("overnight/mixed.jsonl", "w") as f:
        for r in pool.imap_unordered(work, J, chunksize=1):
            f.write(json.dumps(r) + "\n"); f.flush()
    print("ALL DONE", flush=True)
