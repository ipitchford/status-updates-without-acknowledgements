"""Regenerate the manuscript figures (floating point, illustration only; no proof uses these pixels).
Run from the package root:  uv run --no-project --python 3.12 --with numpy --with matplotlib --with mpmath python3 -I code/figures.py
"""
import math, random, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / 'code' / 'independent'))
import ext  # smooth fits of the five printed error rates (independent/ext.py)

OUT = root / 'figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
RATES = [(325, .22), (350, .07), (375, .016), (400, .004), (425, .001)]
C = {'deep': '#183647', 'sea': '#00685E', 'warm': '#B5651D', 'grey': '#8A8A8A'}

def coeffs(n, e, alpha):
    if alpha == 0: return n, n, e, n * n / 2
    a = math.expm1(alpha * n); return n, a, e * (1 + a), a

def cyc(mods, word):
    lin, mult = 0.0, 1.0
    for i in word:
        n, a, b, d = mods[i]; lin, mult = a + b * lin, b * mult
    if mult >= 1: return math.inf
    x = lin / (1 - mult); cost = dur = 0.0
    for i in word:
        n, a, b, d = mods[i]; cost += d + a * x; dur += n; x = a + b * x
    return cost / dur

def sturm(l, m):
    p = l + m
    return [((t + 1) * m) // p - (t * m) // p for t in range(p)]

def fig_sawtooth():
    rng = random.Random(3)
    fig, ax = plt.subplots(figsize=(6.3, 2.2))
    t, age = 0.0, 350.0; T = [0]; A = [age]
    for k in range(9):
        n, e = 350, .3
        T.append(t + n); A.append(age + n)
        t += n; ok = rng.random() > e
        age = n if ok else age + n
        T.append(t); A.append(age)
        ax.axvline(t, color=C['grey'], lw=.4, ls=':')
        ax.text(t - n / 2, 1480, 'delivered' if ok else 'lost', ha='center', fontsize=7, color=C['sea'] if ok else C['warm'])
    ax.plot(T, A, color=C['deep'], lw=1.2); ax.set_ylim(0, 1600)
    ax.set_xlabel('time (channel uses)'); ax.set_ylabel('age at receiver')
    ax.set_title('Age of information: grows at unit rate, drops to the packet length on each delivered update', fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT / 'fig1_sawtooth.pdf'); plt.close(fig)

def fig_length():
    fits = {'smooth fit A (cubic in log error)': ext.fit_poly(3)[0], 'smooth fit B (Gaussian tail)': ext.fit_q()[0]}
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7))
    for ax, alpha, title in ((axs[0], 0, 'ordinary age'), (axs[1], .0122113288, r'exponential age, $\alpha=0.012211$')):
        sc = alpha if alpha else 1
        mods = [coeffs(n, e, alpha) for n, e in RATES]
        J = [cyc(mods, [i]) / sc for i in range(5)]
        ns = np.linspace(325, 425, 201)
        for (lab, f), ls in zip(fits.items(), ('-', '--')):
            vals = []
            for n in ns:
                m = coeffs(n, float(f(n)), alpha); vals.append(cyc([m], [0]) / sc)
            ax.plot(ns, vals, ls, color=C['grey'], lw=1, label=lab)
        ax.plot([n for n, e in RATES], J, 'o', color=C['deep'], ms=4, label='five printed codes (constant)')
        k = int(np.argmin(J)); ax.plot(RATES[k][0], J[k], 'o', mfc='none', mec=C['warm'], ms=9, mew=1.5, label='best constant (400 and 425 tie here)' if alpha else 'best constant')
        if alpha:
            mix = cyc(mods, [3, 4]) / sc
            ax.axhline(mix, color=C['sea'], lw=1.2, label='optimal mix of 400 and 425')
            ax.set_yscale('log'); ax.set_ylim(5e3, 2e5); ax.set_xlim(325, 425)
        else:
            ax.set_ylim(540, 640)
        ax.set_xlabel('code length n (channel uses)'); ax.set_ylabel('long-run average penalty'); ax.set_title(title, fontsize=9)
    axs[1].legend(fontsize=6.5, frameon=False, loc='upper left')
    fig.tight_layout(); fig.savefig(OUT / 'fig2_age_vs_length.pdf'); plt.close(fig)

def fig_alpha():
    al = np.concatenate([np.linspace(.0029, .0034, 120), np.linspace(.0083, .0090, 120), np.linspace(.0119, .0126, 120)])
    share, gain = [], []
    for a in al:
        mods = [coeffs(n, e, a) for n, e in RATES]
        cons = [cyc(mods, [i]) for i in range(5)]; Jc = min(cons); best = (Jc, None)
        for i in range(4):
            pair = [mods[i], mods[i + 1]]
            for p in range(2, 41):
                for m in range(1, p):
                    if math.gcd(m, p) != 1: continue
                    v = cyc(pair, sturm(p - m, m))
                    if v < best[0]: best = (v, (i, m / p))
        i0 = cons.index(Jc)
        share.append(best[1] if best[1] else (i0, None))
        gain.append(100 * (1 - best[0] / Jc))
    fig, axs = plt.subplots(1, 3, figsize=(6.6, 2.4), sharey=True)
    for ax, lo, hi, lab in zip(axs, (.0029, .0083, .0119), (.0034, .0090, .0126), ('350 / 375', '375 / 400', '400 / 425')):
        m = (al >= lo) & (al <= hi)
        ax.plot(al[m], np.array(gain)[m], color=C['sea'], lw=1.3)
        ax.set_title('pair ' + lab, fontsize=8.5); ax.set_xlabel(r'$\alpha$'); ax.ticklabel_format(axis='x', style='sci', scilimits=(0, 0))
    axs[0].set_ylabel('saving over best constant (%)')
    fig.tight_layout(); fig.savefig(OUT / 'fig3_gain_vs_alpha.pdf'); plt.close(fig)

def fig_ceilings():
    def G(e):
        L = 2 / 3; S = 2 / (3 - e); l = (1 - e) * S; D = S - L
        k = np.arange(1, 4000)
        return (D * D * (1 - e ** k) / (L + k * l)).max()
    def Gam(B):
        q = math.sqrt(1 - B); k = np.arange(1, 4000)
        return (1 - q) ** 2 * ((1 - B ** k) / ((1 - B) * (k + 1))).max()
    es = np.linspace(.001, .99, 300)
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.5))
    axs[0].plot(es, [100 * G(e) for e in es], color=C['deep'])
    axs[0].axhline(100 * 0.0421532299697, color=C['grey'], ls=':', lw=1)
    axs[0].text(.02, 100 * .0421532 + .08, 'limit 4.2153%', fontsize=7, color=C['grey'])
    eh = 0.1641894227; axs[0].plot(eh, 100 * G(eh), 'o', color=C['warm'], ms=4)
    axs[0].annotate('five printed codes: at most 0.099%', (eh, 100 * G(eh)), (.02, 2.7), fontsize=7, arrowprops=dict(arrowstyle='->', lw=.6))
    axs[0].set_xlabel('failure-probability cap e of the shortest length'); axs[0].set_ylabel('largest possible saving (%)')
    axs[0].set_title('ordinary age', fontsize=9)
    Bs = np.linspace(.001, .99, 300)
    axs[1].plot(Bs, [100 * Gam(B) for B in Bs], color=C['sea'])
    axs[1].set_xlabel(r'multiplier cap $B=\epsilon\,e^{\alpha n}$ of the shortest length'); axs[1].set_title('exponential age', fontsize=9); axs[1].set_ylabel('largest possible saving (%)')
    fig.tight_layout(); fig.savefig(OUT / 'fig4_ceilings.pdf'); plt.close(fig)

if __name__ == '__main__':
    fig_sawtooth(); fig_length(); fig_alpha(); fig_ceilings(); print('figures written to', OUT)
