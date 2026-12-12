"""Hill-climb from the extremal menus of the two ceilings, adding a third free mode."""
import math, random, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from indep import periodic_cost, necklaces, G_ord, Gamma_exp
W2 = list(necklaces(2, 14)); W3 = list(necklaces(3, 8))
def gain(mods):
    f = min(periodic_cost(mods, (i,)) for i in range(len(mods)))
    W = W2 if len(mods) == 2 else W3
    return 1 - min(periodic_cost(mods, w) for w in W) / f
def ordm(p): return [(n, n, e, n*n/2) for n, e in p]
def expm(p): return [(n, math.expm1(n), b, math.expm1(n)) for n, b in p]
rng = random.Random(7)
for e in (.1, .5, .9):
    S = 2/(3-e); l = (1-e)*S; L = 2/3; cap = G_ord(e, 5000)
    base = [(l, e), (L, 0.0)]
    for K in (2, 3):
        p = base + ([(rng.uniform(.4, 1.2), rng.uniform(0, .9))] if K == 3 else [])
        best = gain(ordm(p)); bp = p
        for it in range(300):
            q = [(n*math.exp(rng.gauss(0, .02)), min(.99, max(0, x+rng.gauss(0, .01)))) for n, x in bp]
            q.sort()
            if q[0][1] > e: continue
            g = gain(ordm(q))
            if g > best: best, bp = g, q
        print('ord e', e, 'K', K, 'gain/cap %.6f' % (best/cap), 'VIOLATION' if best > cap*(1+1e-9) else 'ok', flush=True)
for B in (.25, .5, .9):
    cap = Gamma_exp(B)
    for s in (3.0, 6.0):
        lam = math.expm1(s)/s*(1+math.expm1(s)/(1-B))
        d = s
        for _ in range(200):  # solve K(d) e^d = lam
            f = math.expm1(d)/d*math.exp(d) - lam
            fp = (math.exp(d)*d - math.expm1(d))/d**2*math.exp(d) + math.expm1(d)/d*math.exp(d)
            d -= f/fp
        for K in (2, 3):
            p = [(s, B), (d, 0.0)] + ([(rng.uniform(s, d+1), rng.uniform(0, .9))] if K == 3 else [])
            best = gain(expm(p)); bp = p; g0 = best
            for it in range(300):
                q = [(n*math.exp(rng.gauss(0, .01)), min(.99, max(0, x+rng.gauss(0, .01)))) for n, x in bp]
                q.sort()
                if q[0][1] > B: continue
                g = gain(expm(q))
                if g > best: best, bp = g, q
            print('exp B', B, 's', s, 'K', K, 'start gain/cap %.4f best gain/cap %.6f' % (g0/cap, best/cap), 'VIOLATION' if best > cap*(1+1e-9) else 'ok', flush=True)
