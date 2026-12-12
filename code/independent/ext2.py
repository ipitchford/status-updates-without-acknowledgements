"""Floating-point grid lower bound (Theorem grid) for DENSE menus drawn from the smooth fits in ext.py:
bounds the largest gain of ANY schedule over the best constant in the dense menu."""
import math, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
import gridlb, ext

def run(fitname, alpha, step, eta):
    f = {'poly3': ext.fit_poly(3)[0], 'Qfit': ext.fit_q()[0]}[fitname]
    gridlb.RATES = [(n, float(f(n))) for n in range(325, 426, step)]
    M, dest, cost, tim, amin, U = gridlb.build(alpha, eta)
    L, pol, it = gridlb.howard(dest, cost, tim)
    lam, v = gridlb.evaluate(pol, dest, cost, tim)
    w = gridlb.cycle_word(pol, dest, int(np.argmin(lam)))
    sc = alpha if alpha else 1
    print('%s alpha=%.4f lengths=%d V=%d  best const=%.6f  L_eta=%.6f  max possible gain <= %.4f%%  grid-cycle lengths=%s' % (
        fitname, alpha, len(M), dest.shape[1], U / sc, L / sc, 100 * (1 - L / U), sorted(set(gridlb.RATES[i][0] for i in w))), flush=True)

for fit in ('poly3', 'Qfit'):
    run(fit, 0, 1, 0.02)
    for al, eta in ((.0031064, .0005), (.0086259, .005), (.0122113, .05)):
        run(fit, al, 5, eta)
