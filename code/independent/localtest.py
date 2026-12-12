"""Check of the local dithering coefficient on synthetic smooth ordinary-age menus with exact rationals."""
import sys
from fractions import Fraction as Q
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from indep import periodic_cost, sturmian
for q in (Q(1, 1000), Q(1, 100), Q(1, 30), Q(1, 10)):
    z = lambda n: 20 - Q(n, 2) + q * (n - 10) ** 2          # z(n) = n/(1-eps(n))
    eps = lambda n: 1 - Q(n) / z(n)
    J = lambda n: Q(n, 2) + z(n)
    kappa = 10 * 2 * q - (1 - eps(10)) / 2
    out = []
    for d in (Q(1, 2), Q(1, 10), Q(1, 100)):
        for n1 in (10 + d, 10 - d):
            m0 = (Q(10), Q(10), eps(10), Q(50)); m1 = (n1, n1, eps(n1), n1 * n1 / 2)
            zz = z(10); R = m1[3] + 2 * n1 * zz - (1 - m1[2]) * zz * zz - J(10) * n1
            best = min(periodic_cost([m0, m1], sturmian(l, 1)) for l in range(0, 40))
            out.append((float(d) * (1 if n1 > 10 else -1), float(R / d ** 2), float(1 - best / J(10))))
    print('q=%s kappa=%.4f  (delta, R/delta^2, best gain of single-insertion words)=' % (q, float(kappa)), [(a, round(b, 4), '%.2e' % c) for a, b, c in out])
