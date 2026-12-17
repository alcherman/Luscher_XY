"""Quick location of the line where the magnetization is lost, eps_c(beta), any D. Crude, small boxes.
D >= 3: eps where U = <|m|^4>/<|m|^2>^2 crosses 1.5 at one size.
D = 2 : eps where <|m|^2>(2L)/<|m|^2>(L) crosses 2^(-1/4), i.e. effective eta = 1/4.
Usage: python3 line.py D L sweeps"""
import numpy as np, sys, math, json
from numba import njit
from scan import lattice, wrap

@njit(cache=True)
def run(nbr, eps, beta, sweeps, therm, seed):
    np.random.seed(seed)
    N, z = nbr.shape
    phi = np.zeros(N)
    step = min(1.0, 2.0/max(1.0, abs(beta)))
    m2 = 0.0; m4 = 0.0; n = 0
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
                phi[i] = new
        if sw >= therm and sw % 2 == 0:
            cx = 0.0; cy = 0.0
            for i in range(N):
                cx += math.cos(phi[i]); cy += math.sin(phi[i])
            q = (cx*cx + cy*cy)/N**2
            m2 += q; m4 += q*q; n += 1
    return m2/n, m4/n

if __name__ == "__main__":
    D, L, sweeps = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    nbr = lattice(D, L)[0]
    nbr2 = lattice(D, 2*L)[0] if D == 2 else None
    eps_list = np.arange(0.45, 1.0001, 0.0125)
    betas = [1.2, 1.0, 0.8, 0.6, 0.45, 0.4, 0.3, 0.2, 0.1, 0.05, 0.0, -0.1, -0.2, -0.3, -0.5, -0.75, -1.0, -1.5, -2.0, -3.0, -4.0]
    res = []
    for b in betas:
        prev = None; found = None
        for e in eps_list:
            eps = min(e*math.pi, math.pi)
            if D == 2:
                a = run(nbr, eps, b, sweeps, sweeps//2, 3)[0]; c = run(nbr2, eps, b, sweeps, sweeps//2, 4)[0]
                val = 2**-0.25 - c/a          # > 0 once eta_eff > 1/4
            else:
                m2, m4 = run(nbr, eps, b, sweeps, sweeps//2, 3)
                val = m4/m2**2 - 1.5          # > 0 once U > 1.5
            if prev is not None and prev[1] <= 0 < val:
                found = prev[0] + (e - prev[0])*(-prev[1])/(val - prev[1]); break
            if prev is None and val > 0:
                found = float(e); break       # already lost at the first eps scanned
            prev = (e, val)
        res.append([b, found])
        print(D, b, found, flush=True)
    json.dump({"D": D, "L": L, "line": res}, open("line_D%d.json" % D, "w"))
