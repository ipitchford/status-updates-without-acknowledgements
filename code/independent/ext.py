"""Extension checks: (1) the ordinary-age ceiling applied to the five-code menu; (2) the local dithering
coefficient kappa = n J'' - 2(1-b) z'^2 at the best constant of a smooth continuous menu (mixing two nearby
lengths helps iff kappa < 0); (3) a pairwise scan of R(n1) over all n1 on a fine grid for smooth fits of the
five LDPC points.  mpmath, 50 digits; derivatives by mpmath.diff on analytic fits."""
import math
import mpmath as mp
mp.mp.dps = 50

PTS = [(325, mp.mpf('0.22')), (350, mp.mpf('0.07')), (375, mp.mpf('0.016')), (400, mp.mpf('0.004')), (425, mp.mpf('0.001'))]

def G_ord(e, kmax=20000):
    L = mp.mpf(2) / 3; S = 2 / (3 - e); l = (1 - e) * S; D = S - L
    return max(D * D * (1 - e ** k) / (L + k * l) for k in range(1, kmax))

def fit_poly(deg):
    # least squares for log(eps) as polynomial in t=(n-375)/25
    import itertools
    X = mp.matrix([[mp.mpf((n - 375) / 25) ** j for j in range(deg + 1)] for n, e in PTS])
    y = mp.matrix([mp.log(e) for n, e in PTS])
    coef = mp.lu_solve(X.T * X, X.T * y)
    return lambda n: mp.e ** sum(coef[j] * ((n - 375) / 25) ** j for j in range(deg + 1)), coef

def fit_q():
    # eps = Q((n-m)/s): least squares in Q^{-1}(eps) which is linear in n
    qi = [(-mp.sqrt(2) * mp.erfinv(2 * e - 1)) for n, e in PTS]
    ns = [mp.mpf(n) for n, e in PTS]
    nb = sum(ns) / 5; qb = sum(qi) / 5
    slope = sum((a - nb) * (b - qb) for a, b in zip(ns, qi)) / sum((a - nb) ** 2 for a in ns)
    return lambda n: mp.erfc((qb + slope * (n - nb)) / mp.sqrt(2)) / 2, (slope, qb, nb)

def family(eps, alpha):
    def coeff(n):
        e = eps(n)
        if alpha == 0: return n, e, n * n / 2       # a, b, d
        a = mp.expm1(alpha * n); return a, e * (1 + a), a
    def z(n):
        a, b, d = coeff(n); return a / (1 - b)
    def J(n):
        a, b, d = coeff(n); return (d + a * z(n)) / n
    return coeff, z, J

def analyse(eps, alpha, lo=325, hi=425, grid=400):
    coeff, z, J = family(eps, alpha)
    ns = [lo + (hi - lo) * mp.mpf(k) / grid for k in range(grid + 1)]
    vals = [(J(n) if coeff(n)[1] < 1 else mp.inf, n) for n in ns]
    Jb, nb = min(vals)
    # refine interior minimum
    if lo < nb < hi:
        nb = mp.findroot(lambda n: mp.diff(J, n), nb); Jb = J(nb)
    a, b, d = coeff(nb); zs = z(nb)
    kappa = nb * mp.diff(J, nb, 2) - 2 * (1 - b) * mp.diff(z, nb) ** 2 if lo < nb < hi else None
    # pairwise residuals against anchor nb
    Rmin = mp.inf; Rarg = None
    for n1 in ns:
        a1, c, d1 = coeff(n1)
        R = d1 + 2 * a1 * zs - (1 - c) * zs * zs - Jb * n1
        if R < Rmin: Rmin, Rarg = R, n1
    return nb, Jb, kappa, Rmin, Rarg

if __name__ == '__main__':
    # (1) ceiling applied to five codes
    J350 = mp.mpf(51275) / 93
    l = mp.mpf(325) / J350; e_hat = (2 - 3 * l) / (2 - l)
    print('five-code ordinary ceiling: s/J_fix =', mp.nstr(l, 10), 'e_hat =', mp.nstr(e_hat, 10), 'G(e_hat) % =', mp.nstr(100 * G_ord(e_hat), 8),
          ' G(0.22) % =', mp.nstr(100 * G_ord(mp.mpf('0.22')), 8))
    fits = {'poly2': fit_poly(2)[0], 'poly3': fit_poly(3)[0], 'Qfit': fit_q()[0]}
    for name, f in fits.items():
        print(name, 'fitted eps at 325..425:', [mp.nstr(f(n), 4) for n, e in PTS])
    # (2)+(3) ordinary and a range of alpha
    alphas = [0] + [mp.mpf(k) / 10000 for k in (10, 20, 30, 31, 32, 40, 50, 60, 70, 80, 85, 86, 87, 90, 100, 110, 120, 121, 122, 124, 130, 140, 150)]
    for name, f in fits.items():
        for al in alphas:
            nb, Jb, kappa, Rmin, Rarg = analyse(f, al)
            sc = al if al else 1
            print('%-5s alpha=%-7s n*=%-9s J*=%-14s kappa=%-12s minR=%-12s at n1=%s' % (
                name, mp.nstr(al, 4), mp.nstr(nb, 6), mp.nstr(Jb / sc, 9), mp.nstr(kappa, 4) if kappa is not None else 'endpoint',
                mp.nstr(Rmin, 4), mp.nstr(Rarg, 5)), flush=True)
