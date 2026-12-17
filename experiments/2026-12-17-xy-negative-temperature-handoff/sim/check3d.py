"""Coordinator's minimal sanity check, D = 3, negative beta. Not production.
Single-site Metropolis with two moves: a small step, and a mirror of the spin
about the direction of the summed neighbor spins (lets a height jump by two).
Measures <|m|^2>, <|m_s|^2>, <|Q_s|^2> (staggered e^{2i phi}), A = |m_e|^2-|m_o|^2, vortex density."""
import numpy as np, sys, math
from numba import njit

@njit(cache=True)
def wrap(x):
    return (x + math.pi) % (2*math.pi) - math.pi

@njit(cache=True)
def run(L, eps, beta, sweeps, therm, hot, seed):
    np.random.seed(seed)
    N = L**3
    phi = np.zeros((L, L, L))
    if hot:  # staggered-nematic start: even sites 0 or pi, odd sites +-pi/2 (allowed only if eps > pi/2)
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    r = math.pi if np.random.random() < .5 else 0.0
                    phi[x, y, z] = r if (x+y+z) % 2 == 0 else r + math.pi/2
    step = min(1.0, 2.0/max(1.0, abs(beta)))
    acc = np.zeros(6); n = 0
    for sw in range(sweeps + therm):
        for it in range(N):
            x = np.random.randint(L); y = np.random.randint(L); z = np.random.randint(L)
            nb = np.empty(6)
            nb[0] = phi[(x+1) % L, y, z]; nb[1] = phi[(x-1) % L, y, z]
            nb[2] = phi[x, (y+1) % L, z]; nb[3] = phi[x, (y-1) % L, z]
            nb[4] = phi[x, y, (z+1) % L]; nb[5] = phi[x, y, (z-1) % L]
            old = phi[x, y, z]
            if np.random.random() < .5:
                new = old + step*(2*np.random.random() - 1)
            else:
                sx = 0.0; sy = 0.0
                for j in range(6):
                    sx += math.cos(nb[j]); sy += math.sin(nb[j])
                new = 2*math.atan2(sy, sx) - old
            ok = True; dE = 0.0
            for j in range(6):
                d = wrap(new - nb[j])
                if abs(d) >= eps:
                    ok = False; break
                dE += -math.cos(d) + math.cos(wrap(old - nb[j]))
            if ok and (beta*dE <= 0 or np.random.random() < math.exp(-beta*dE)):
                phi[x, y, z] = new
        if sw >= therm:
            mr = mi = sr = si = qr = qi = er = ei = orr = oi = 0.0
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        p = phi[x, y, z]; c = math.cos(p); s = math.sin(p)
                        sg = 1.0 if (x+y+z) % 2 == 0 else -1.0
                        mr += c; mi += s; sr += sg*c; si += sg*s
                        qr += sg*math.cos(2*p); qi += sg*math.sin(2*p)
                        if sg > 0: er += c; ei += s
                        else: orr += c; oi += s
            nv = 0
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        a = phi[x, y, z]; b = phi[(x+1) % L, y, z]; c2 = phi[(x+1) % L, (y+1) % L, z]; d = phi[x, (y+1) % L, z]
                        w = wrap(b-a) + wrap(c2-b) + wrap(d-c2) + wrap(a-d)
                        if abs(w) > 1.0: nv += 1
            acc[0] += (mr*mr + mi*mi)/N**2; acc[1] += (sr*sr + si*si)/N**2; acc[2] += (qr*qr + qi*qi)/N**2
            me = (er*er + ei*ei)/(N/2)**2; mo = (orr*orr + oi*oi)/(N/2)**2
            acc[3] += max(me, mo); acc[4] += min(me, mo); acc[5] += nv/N; n += 1
    return acc/n

if __name__ == "__main__":
    L = 6; beta = -20.0
    print("D=3 L=%d beta=%g  (s = |beta|(eps - pi/2))" % (L, beta))
    print("   s     eps   start |   m^2    ms^2    Qs^2  m_big^2 m_small^2  rho_v(xy)")
    for s in (-0.5, 0.3, 1.5):
        eps = math.pi/2 + s/abs(beta)
        for hot in ((False,) if s < 0 else (False, True)):
            r = run(L, eps, beta, 6000, 3000, hot, 1)
            print("%5.2f  %.4f  %s | %s" % (s, eps, "nem " if hot else "cold", "  ".join("%.4f" % v for v in r)))
