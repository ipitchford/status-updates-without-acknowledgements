"""Independent re-derivation of the main claims (written from the model, not from the bundle code).

Model: block of duration n starts with age A, integrates f(A+s) for s in [0,n);
on success (prob 1-eps) age becomes n, otherwise A+n.
Ordinary: x=E A, block cost n*x + n^2/2, next x = n + eps*x.
Exponential (cost times alpha): x=E(e^{alpha A}-1), block cost (e^{alpha n}-1)(1+x), next x=(e^{an}-1)+eps e^{an} x.
"""
import itertools, math, random, sys
from fractions import Fraction as Q
import mpmath as mp

mp.mp.dps = 60

def ordinary(n, e):
    return (Q(n), Q(n), Q(e), Q(n) * Q(n) / 2)          # (n, a, b, d)

def expo(n, e, alpha):
    a = mp.expm1(alpha * n)
    e = mp.mpf(e.numerator) / e.denominator if isinstance(e, Q) else mp.mpf(e)
    return (mp.mpf(n), a, e * (1 + a), a)

def periodic_cost(modes, word):
    """Cost per unit time of repeating word, from its periodic equilibrium (direct, no closed forms)."""
    lin, mult = 0, 1
    for i in word:
        n, a, b, d = modes[i]
        lin, mult = a + b * lin, b * mult
    if mult >= 1:
        return math.inf
    x = lin / (1 - mult)
    cost = dur = 0
    for i in word:
        n, a, b, d = modes[i]
        cost += d + a * x; dur += n; x = a + b * x
    return cost / dur

def necklaces(k, maxp):
    for p in range(1, maxp + 1):
        for w in itertools.product(range(k), repeat=p):
            # keep lexicographically smallest rotation only, primitive or not
            if all(w <= w[s:] + w[:s] for s in range(1, p)):
                yield w

def sturmian(l, m):
    """l zeros, m ones, evenly spread."""
    p = l + m
    return tuple(((t + 1) * m) // p - (t * m) // p for t in range(p))

def check_identity():
    import sympy as sp
    a0, b0, d0, n0, a1, c, d1, n1, x = sp.symbols('a0 b0 d0 n0 a1 c d1 n1 x')
    z = a0 / (1 - b0); J0 = (d0 + a0 * z) / n0
    g = a1 - (1 - c) * z
    R = d1 + 2 * a1 * z - (1 - c) * z ** 2 - J0 * n1
    e0 = sp.simplify(d0 + a0 * x - J0 * n0 + z * (a0 + b0 * x - x))
    e1 = sp.simplify(d1 + a1 * x - J0 * n1 + z * (a1 + c * x - x) - (R + g * (x - z)))
    # identity (two): R = n1 (J1-J0) - (1-c)(z1-z0)^2
    z1 = a1 / (1 - c); J1 = (d1 + a1 * z1) / n1
    e2 = sp.simplify(R - (n1 * (J1 - J0) - (1 - c) * (z1 - z) ** 2))
    return e0, e1, e2

def binary_theory(m0, m1, rmax=400, mmax=40):
    """min over rational r=l/m (m<=mmax) of J(r) from the series formula, computed by direct truncated sums."""
    n0, a0, b, d0 = m0; n1, a1, c, d1 = m1
    z = a0 / (1 - b); J0 = (d0 + a0 * z) / n0; g = a1 - (1 - c) * z
    R = d1 + 2 * a1 * z - (1 - c) * z * z - J0 * n1
    def psi(t):
        h = math.floor(t); f = t - h
        return (1 - f) * b ** h + f * b ** (h + 1)
    best = (J0, None)
    for m in range(1, mmax + 1):
        for l in range(0, rmax):
            if math.gcd(l, m) != 1: continue
            r = l / m
            if c * b ** r >= 1: continue
            S = 0.0; k = 1
            while True:
                ps = psi(k * r)
                if ps <= 0 or c == 0 and k > 1: break
                term = math.exp((k - 1) * math.log(c) + math.log(ps)) if c > 0 else ps
                S += term; k += 1
                if term < 1e-18 or k > 20000: break
            J = J0 + (R + g * g * S) / (n1 + n0 * r)
            if J < best[0]: best = (J, (l, m))
    return float(J0), float(R), float(g), best

def test_binary_random(trials=300, seed=1):
    rng = random.Random(seed); worst = 0; fails = []
    for _ in range(trials):
        n0, n1 = rng.randint(1, 20), rng.randint(1, 20)
        e0, e1 = Q(rng.randint(0, 99), 100), Q(rng.randint(0, 100), 100)
        if rng.random() < .5:
            al = rng.choice([0.05, 0.1, 0.2])
            m0, m1 = [tuple(float(v) for v in expo(n, e, al)) for n, e in ((n0, e0), (n1, e1))]
        else:
            m0, m1 = [tuple(float(v) for v in ordinary(n, e)) for n, e in ((n0, e0), (n1, e1))]
        if m0[2] >= 1: continue
        J0, R, g, (Jt, lm) = binary_theory(m0, m1, rmax=60, mmax=12)
        bf = min(periodic_cost([m0, m1], w) for w in necklaces(2, 12))
        # brute force over periods <=12 can never beat the theoretical optimum
        if bf < Jt * (1 - 1e-9): fails.append((n0, e0, n1, e1, bf, Jt))
        # R>=0 <=> constant optimal: if R<0 some word must beat J0
        if R < -1e-9 * abs(J0 * n1) and bf >= J0 * (1 - 1e-12):
            # may need a longer period; try single 1 after l zeros
            ok = any(periodic_cost([m0, m1], (0,) * l + (1,)) < J0 for l in range(0, 3000))
            if not ok: fails.append(('R<0 but no improving word', n0, e0, n1, e1, R))
        if R >= 0 and bf < J0 * (1 - 1e-12): fails.append(('R>=0 but word beats constant', n0, e0, n1, e1, R, bf, J0))
        worst = max(worst, (Jt - bf) / Jt)
    return fails, worst

def G_ord(e, kmax=100000):
    L = 2 / 3; S = 2 / (3 - e); l = (1 - e) * S; D = S - L
    return max(D * D * (1 - e ** k) / (L + k * l) for k in range(1, kmax))

def Gamma_exp(B):
    q = math.sqrt(1 - B)
    return (1 - q) ** 2 * max((1 - B ** k) / ((1 - B) * (k + 1)) for k in range(1, 5000))

def test_ceilings(trials=400, seed=2):
    rng = random.Random(seed); out = []
    worst_o = worst_x = 0
    for _ in range(trials):
        K = rng.randint(2, 4)
        ns = sorted(rng.uniform(1, 10) for _ in range(K))
        es = [rng.uniform(0, .95) for _ in range(K)]
        # ordinary
        mods = [tuple(float(v) for v in (n, n, e, n * n / 2)) for n, e in zip(ns, es)]
        fixed = min(periodic_cost(mods, (i,)) for i in range(K))
        best = min(periodic_cost(mods, w) for w in necklaces(K, 7 if K <= 3 else 5))
        gain = 1 - best / fixed; cap = G_ord(min(e for n, e in zip(ns, es) if n == ns[0]), 3000)
        worst_o = max(worst_o, gain / cap if cap > 0 else 0)
        if gain > cap + 1e-12: out.append(('ord', ns, es, gain, cap))
        # exponential, alpha=1 scale
        al = rng.uniform(.05, .6)
        mods = [tuple(float(v) for v in expo(n, e, al)) for n, e in zip(ns, es)]
        if all(m[2] >= 1 for m in mods): continue
        B = mods[0][2]
        if B >= 1: continue
        fixed = min(periodic_cost(mods, (i,)) for i in range(K))
        best = min(periodic_cost(mods, w) for w in necklaces(K, 7 if K <= 3 else 5))
        gain = 1 - best / fixed; cap = Gamma_exp(B)
        worst_x = max(worst_x, gain / cap if cap > 0 else 0)
        if gain > cap + 1e-12: out.append(('exp', ns, es, al, gain, cap))
    return out, worst_o, worst_x

def extremal_checks():
    res = {}
    # ordinary e=1/10: durations 27,29 errors 1/10, 0 -> gain 3/8120 exactly
    m = [ordinary(27, Q(1, 10)), ordinary(29, 0)]
    J = periodic_cost(m, (0, 1)); fixed = min(periodic_cost(m, (0,)), periodic_cost(m, (1,)))
    res['e=0.1 alternation'] = (J, fixed, 1 - J / fixed)
    res['G(0.1) formula'] = Q(1, 100) * Q(9, 10) / (3 * Q(29, 10) * Q(28, 10))
    T = mp.findroot(lambda t: mp.e ** t - t - mp.mpf(5) / 3, 1)
    res['T'] = T; res['exp(-T)/9'] = mp.e ** (-T) / 9
    res['G table'] = {e: 100 * G_ord(e) for e in (.01, .05, .1, .22, .5, .7, .9)}
    res['G(.999999)'] = 100 * G_ord(.999999, 10 ** 6)
    res['Gamma'] = {B: 100 * Gamma_exp(B) for B in (.25, .5, .9)}
    return res

def five_codes():
    rates = [(325, Q(22, 100)), (350, Q(7, 100)), (375, Q(16, 1000)), (400, Q(4, 1000)), (425, Q(1, 1000))]
    out = {}
    mods = [ordinary(n, e) for n, e in rates]
    out['ordinary fixed'] = [periodic_cost(mods, (i,)) for i in range(5)]
    # anchor test at 350: all g_i>=0 and R_i>=0 gives global optimality (x_t>=z along every word)
    n0, a0, b, d0 = mods[1]; z = a0 / (1 - b); J0 = (d0 + a0 * z) / n0
    out['ordinary anchor 350'] = [(a - (1 - c) * z, d + 2 * a * z - (1 - c) * z * z - J0 * n) for (n, a, c, d) in mods]
    out['brute ordinary <=6'] = min((periodic_cost(mods, w), w) for w in necklaces(5, 6))
    # exponential alpha = 0.005 with interval arithmetic
    iv = mp.iv; iv.dps = 50
    al = iv.mpf('0.005')
    m = []
    for n, e in rates:
        a = iv.exp(al * n) - 1
        m.append((n, a, iv.mpf(e.numerator) / e.denominator * (1 + a), a))
    n0, a0, b, d0 = m[2]; z = a0 / (1 - b); J0 = (d0 + a0 * z) / n0
    out['exp375 unscaled'] = J0 / al
    out['exp anchor 375'] = [(str(a - (1 - c) * z), str(d + 2 * a * z - (1 - c) * z * z - J0 * n)) for (n, a, c, d) in m]
    return out

def scan_alpha(alphas):
    """For each alpha: best constant, best pair alternation over rationals, and brute force over all 5-letter words up to period 5."""
    rates = [(325, .22), (350, .07), (375, .016), (400, .004), (425, .001)]
    rows = []
    for al in alphas:
        mods = [tuple(float(v) for v in expo(n, e, al)) for n, e in rates]
        consts = [periodic_cost(mods, (i,)) for i in range(5)]
        Jc = min(consts)
        bestpair = (Jc, None)
        for i, j in itertools.combinations(range(5), 2):
            for p in range(2, 13):
                for m1 in range(1, p):
                    w = tuple(i if s == 0 else j for s in sturmian(p - m1, m1))
                    v = periodic_cost(mods, w)
                    if v < bestpair[0]: bestpair = (v, w)
        bf = min((periodic_cost(mods, w), w) for w in necklaces(5, 5))
        rows.append((al, Jc / al, consts.index(Jc), bestpair[0] / al, bestpair[1], bf[0] / al, bf[1], 100 * (1 - bestpair[0] / Jc)))
    return rows

def residual_root(i, j, lo, hi):
    """alpha where R of mode j against anchor i vanishes (high precision)."""
    rates = [(325, '0.22'), (350, '0.07'), (375, '0.016'), (400, '0.004'), (425, '0.001')]
    def R(al):
        (n, a, b, d), (m, c, t, f) = [expo(rates[k][0], mp.mpf(rates[k][1]), al) for k in (i, j)]
        z = c / (1 - t) if False else a / (1 - b)
        J0 = (d + a * z) / n
        return f + 2 * c * z - (1 - t) * z * z - J0 * m
    return mp.findroot(R, (mp.mpf(lo)+mp.mpf(hi))/2)

def tie_peak(i, j, lo, hi):
    rates = [(325, '0.22'), (350, '0.07'), (375, '0.016'), (400, '0.004'), (425, '0.001')]
    def fixed(k, al):
        n, a, b, d = expo(rates[k][0], mp.mpf(rates[k][1]), al)
        return (d + a * a / (1 - b)) / n
    t = mp.findroot(lambda al: fixed(i, al) - fixed(j, al), (mp.mpf(lo)+mp.mpf(hi))/2)
    mods = [expo(n, mp.mpf(e), t) for n, e in rates]
    alt = periodic_cost(mods, (i, j))
    return t, 100 * (1 - alt / fixed(i, t))

def benchmark():
    al = mp.mpf('0.02')
    mods = [expo(50, mp.mpf('0.35'), al), expo(121, mp.mpf('0.02'), al)]
    c0, c1 = periodic_cost(mods, (0,)) / al, periodic_cost(mods, (1,)) / al
    best = min((periodic_cost(mods, (0,) * k + (1,)) / al, k) for k in range(0, 30))
    bf = min((periodic_cost(mods, w) / al, w) for w in necklaces(2, 16))
    return c0, c1, best, bf, 100 * (1 - best[0] / min(c0, c1))

if __name__ == '__main__':
    part = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if part in ('all', 'identity'):
        print('identities (should be 0,0,0):', check_identity())
    if part in ('all', 'extremal'):
        for k, v in extremal_checks().items(): print(k, v)
    if part in ('all', 'five'):
        for k, v in five_codes().items(): print(k, v)
        print('ties/peaks:')
        for (i, j, lo, hi) in ((1, 2, .0030, .0033), (2, 3, .0084, .0089), (3, 4, .0120, .0125)):
            t, pk = tie_peak(i, j, lo, hi)
            print(' pair', i, j, 'tie alpha', mp.nstr(t, 12), 'peak % at tie', mp.nstr(pk, 12))
        print('entry/exit (R of other mode vs anchor = 0):')
        for (anc, oth, guess) in ((1, 2, .00301), (2, 1, .00322), (2, 3, .00847), (3, 2, .00883), (3, 4, .01204), (4, 3, .01246)):
            print(' anchor', anc, 'other', oth, mp.nstr(residual_root(anc, oth, guess * .999, guess * 1.001), 12))
        print('divergence alpha log(1000)/425 =', mp.nstr(mp.log(1000) / 425, 12))
    if part in ('all', 'bench'):
        print('benchmark 50/121:', benchmark())
    if part in ('all', 'scan'):
        al = [round(.0005 * k, 6) for k in range(1, 33)] + [.00305, .0031064, .00315, .00862, .0086259, .0087, .01205, .0122113, .0124]
        for r in scan_alpha(sorted(al)):
            print('alpha %.7f bestconst %.6f (mode %d) bestpair %.6f %s brute5 %.6f %s gain%% %.5f' % r)
    if part in ('all', 'random'):
        f, w = test_binary_random()
        print('binary random fails:', f, 'max (theory-brute)/theory', w)
        f, wo, wx = test_ceilings()
        print('ceiling fails:', f, 'max gain/cap ordinary', wo, 'exp', wx)
