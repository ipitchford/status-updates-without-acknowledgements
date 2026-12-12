"""Independent global lower bound for the five-code menu (floating-point cross-check, not a certificate).
States are rounded down to a grid of mesh eta and capped at H; every trajectory of the true system costs at
least the minimum cycle ratio L of this graph.  Repeating the minimising cycle in the true system costs at most
L/(1-eta/a_min).  Minimum cycle ratio by Howard policy iteration, vectorised with pointer doubling."""
import math, sys
import numpy as np

RATES = [(325, .22), (350, .07), (375, .016), (400, .004), (425, .001)]

def coeffs(alpha):
    out = []
    for n, e in RATES:
        if alpha == 0: out.append((n, n, e, n * n / 2))
        else:
            a = math.expm1(alpha * n); out.append((n, a, e * (1 + a), a))
    return out

def build(alpha, eta):
    M = coeffs(alpha)
    stable = [(d + a * a / (1 - b)) / n for n, a, b, d in M if b < 1]
    U = min(stable); amin = min(a for n, a, b, d in M)
    r = [max(0, (U * n - d) / a) for n, a, b, d in M]
    H = max([amin] + r + [a + b * ri for (n, a, b, d), ri in zip(M, r)]) * 1.001
    N = int(math.ceil(H / eta)); x = np.arange(N + 1) * eta
    dest = np.empty((len(M), N + 1), dtype=np.int64); cost = np.empty((len(M), N + 1)); tim = np.empty(len(M))
    for i, (n, a, b, d) in enumerate(M):
        dest[i] = np.minimum(N, np.floor((a + b * x) / eta).astype(np.int64))
        cost[i] = d + a * x; tim[i] = n
    return M, dest, cost, tim, amin, U

def evaluate(pol, dest, cost, tim, steps=40):
    V = dest.shape[1]; idx = np.arange(V)
    f = dest[pol, idx]; c = cost[pol, idx]; t = tim[pol]
    g = f.copy()
    for _ in range(steps):  # 2^40 steps: land on cycle
        g = g[g]
    oncyc = np.zeros(V, bool); oncyc[g] = True
    # representative = min index on each cycle, by doubling min along cycle nodes
    rep = np.where(oncyc, idx, V); h = f.copy(); mn = idx.copy()
    for _ in range(steps):
        mn = np.minimum(mn, mn[h]); h = h[h]
    rep = mn  # for cycle nodes: min over its cycle; for others min over path+cycle (fixed below)
    rep_of = rep[g]  # representative of the cycle each node reaches
    cid = np.where(oncyc, rep, -1)
    s_c = np.bincount(rep[oncyc], weights=c[oncyc], minlength=V)
    s_t = np.bincount(rep[oncyc], weights=t[oncyc], minlength=V)
    lam_rep = np.full(V, np.inf); m = s_t > 0; lam_rep[m] = s_c[m] / s_t[m]
    lam = lam_rep[rep_of]
    # potentials: make reps absorbing with zero weight
    w = c - lam * t; ff = f.copy(); isrep = oncyc & (rep == idx)
    ff[isrep] = idx[isrep]; w = np.where(isrep, 0.0, w)
    # but a rep's own outgoing weight must be counted for nodes passing through: v(rep)=0 by convention
    v = w.copy(); h = ff.copy()
    for _ in range(steps):
        v = v + v[h]; h = h[h]
    return lam, v

def howard(dest, cost, tim, iters=200):
    K, V = dest.shape; idx = np.arange(V)
    pol = np.argmin(cost - 0 * tim[:, None], axis=0)
    for it in range(iters):
        lam, v = evaluate(pol, dest, cost, tim)
        lam_next = lam[dest]                       # K x V
        best_l = lam_next.min(axis=0)
        newpol = pol.copy()
        imp1 = best_l < lam - 1e-12 * np.abs(lam)
        newpol[imp1] = np.argmin(lam_next, axis=0)[imp1]
        if not imp1.any():
            val = np.where(np.isclose(lam_next, lam[None, :], rtol=1e-12, atol=0), cost - lam[None, :] * tim[:, None] + v[dest], np.inf)
            bv = val.min(axis=0)
            imp2 = bv < v - 1e-9 * (1 + np.abs(v))
            newpol[imp2] = np.argmin(val, axis=0)[imp2]
            if not imp2.any():
                return lam.min(), pol, it
        pol = newpol
    return lam.min(), pol, -1

def cycle_word(pol, dest, start):
    seen = {}; x = start; seq = []
    while x not in seen:
        seen[x] = len(seq); seq.append(int(pol[x])); x = int(dest[pol[x], x])
    return seq[seen[x]:]

if __name__ == '__main__':
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    from indep import periodic_cost
    cases = [('ordinary', 0, .05), ('alpha=.005', .005, .01), ('350/375 tie', .0031063988, .0005),
             ('375/400 tie', .0086259057, .005), ('Z=1.358', math.log(1.358) / 25, .05), ('400/425 tie', .0122113288, .05)]
    for name, al, eta in cases:
        M, dest, cost, tim, amin, U = build(al, eta)
        L, pol, it = howard(dest, cost, tim)
        lamv, v = evaluate(pol, dest, cost, tim)
        x0 = int(np.argmin(lamv)); w = cycle_word(pol, dest, x0)
        Jw = periodic_cost(M, tuple(w))
        sc = al if al else 1
        print('%-12s V=%d iters=%d  L_eta=%.6f  word=%s cost=%.6f  upper L/(1-eta/a)=%.6f  best const=%.6f' % (
            name, dest.shape[1], it, L / sc, [RATES[i][0] for i in w][:12], Jw / sc, L / (1 - eta / amin) / sc, U / sc), flush=True)
