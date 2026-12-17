"""Quick, crude scan of the constrained XY model in the (eps, beta) plane, any D. Not production.
Single-site Metropolis (small step + mirror about the summed neighbor direction), aligned start.
Usage: python3 scan.py D L sweeps"""
import numpy as np, sys, math, json
from numba import njit

def lattice(D, L):
    N = L**D
    idx = np.arange(N)
    coords = np.stack([(idx // L**d) % L for d in range(D)], 1)
    nbr = np.empty((N, 2*D), np.int64)
    for d in range(D):
        for k, sgn in enumerate((1, -1)):
            c = coords.copy(); c[:, d] = (c[:, d] + sgn) % L
            nbr[:, 2*d + k] = (c * (L**np.arange(D))).sum(1)
    return nbr, (coords.sum(1) % 2 == 0)

@njit(cache=True)
def wrap(x):
    return (x + math.pi) % (2*math.pi) - math.pi

@njit(cache=True)
def run(nbr, even, eps, beta, sweeps, therm, seed):
    np.random.seed(seed)
    N, z = nbr.shape
    phi = np.zeros(N)
    step = min(1.0, 2.0/max(1.0, abs(beta)))
    acc = np.zeros(4); n = 0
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
            er = ei = orr = oi = qr = qi = 0.0
            for i in range(N):
                c = math.cos(phi[i]); s = math.sin(phi[i])
                if even[i]:
                    er += c; ei += s; qr += math.cos(2*phi[i]); qi += math.sin(2*phi[i])
                else:
                    orr += c; oi += s; qr -= math.cos(2*phi[i]); qi -= math.sin(2*phi[i])
            acc[0] += ((er+orr)**2 + (ei+oi)**2)/N**2
            acc[1] += ((er-orr)**2 + (ei-oi)**2)/N**2
            acc[2] += (qr*qr + qi*qi)/N**2
            acc[3] += abs((er*er + ei*ei) - (orr*orr + oi*oi))/(N/2)**2
            n += 1
    return acc/n

if __name__ == "__main__":
    D, L, sweeps = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    nbr, even = lattice(D, L)
    eps_list = [round(x, 4) for x in np.arange(0.30, 1.0001, 0.025)]       # in units of pi
    beta_list = [1.0, 0.5, 0.0, -0.5, -1.0, -1.5, -2.0, -3.0, -4.0, -6.0, -8.0, -12.0]
    out = {"D": D, "L": L, "sweeps": sweeps, "eps_over_pi": eps_list, "beta": beta_list, "m2": [], "ms2": [], "Qs2": [], "A": []}
    for b in beta_list:
        rows = [run(nbr, even, min(e*math.pi, math.pi), b, sweeps, sweeps//2, 7) for e in eps_list]
        for k, key in enumerate(("m2", "ms2", "Qs2", "A")):
            out[key].append([float(r[k]) for r in rows])
        print("D", D, "beta", b, "done", flush=True)
    json.dump(out, open("scan_D%d.json" % D, "w"))
