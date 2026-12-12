#!/usr/bin/env python3
"""Choose a repeating schedule for independent losses without feedback.

Examples from Wegener and Jorswieck, Table I, run from the research folder

  python3 code/decide.py 325,.22 350,.07 375,.016 400,.004 425,.001
  python3 code/decide.py 400,.004 425,.001 --z 1.358 --unit 25
  python3 code/decide.py 325,.22 350,.07 375,.016 400,.004 425,.001 --z 1.358 --unit 25 --step 1/4

Enter durations and failure probabilities as fractions or decimals. The default
objective is ordinary age. For exponential age set Z = exp(alpha * unit) > 1
and use integer durations divisible by unit. All decisions use exact rationals
for the supplied inputs. The displayed unscaled exponential costs use a rounded
logarithm. These guarantees do not incorporate sampling error in measured rates.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from argparse import ArgumentParser, ArgumentTypeError, RawDescriptionHelpFormatter
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as Q
import binary
import grid


def rational(text):
    try:
        return Q(text)
    except (ValueError, ZeroDivisionError):
        raise ArgumentTypeError(f'expected a decimal or fraction, received {text!r}') from None


def mode(text):
    try:
        n, e = map(rational, text.split(','))
    except ValueError:
        raise ArgumentTypeError(f'expected duration,error in {text!r}') from None
    if n <= 0 or not 0 <= e <= 1:
        raise ArgumentTypeError('use positive durations and failure probabilities in [0,1]')
    return n, e


def dec(v):
    return Decimal(v.numerator) / Decimal(v.denominator)


def choose(rows, anchor, limit, step):
    """Return a period of input indices, lower bound (if known), and status."""
    i = rows[anchor]
    fixed = binary.base(i, i)[0]
    if len(rows) == 2:
        order = (anchor, 1-anchor)
        counts, cost, status = binary.search(i, rows[order[1]], limit=limit)
        period = [order[j] for j in binary.word(*counts)]
        if status == 'upper only':
            return period, None, f'upper only (period cutoff {limit})'
        return period, cost, 'optimal by binary ' + (
            'slope test' if status == 'slope test' else 'constant test')
    # A common sign makes all pair contributions nonnegative.
    residuals = [binary.base(i, row)[1:] for row in rows]
    if (all(r >= 0 for g, r in residuals) and
            (all(g >= 0 for g, r in residuals) or all(g <= 0 for g, r in residuals))):
        return [anchor], fixed, 'optimal by common-sign constant test'
    amin = min(a for n, a, b, d in rows)
    if step is None:
        # Keep the automatic graph small. Explicit --step gives full control.
        cap = Q(0)
        for n, a, b, d in rows:
            r = max(Q(0), (fixed*n-d)/a)
            cap = max(cap, r, a+b*r)
        step = max(amin/32, cap/10000)
        if step >= amin:
            return best_pair(rows, anchor, limit, [anchor]), None, (
                'upper only (large grid, specify --step below '
                f'{dec(amin):.8g} to compute bounds)')
    result = grid.solve(rows, step)
    print(f"Grid mesh approximately {dec(step):.10g} with {result['size']} states")
    period = [anchor] if result['upper'] == fixed else result['word']
    # The grid word is feasible but need not be the best schedule found so far.
    # Also try the optimal two-mode schedule of the anchor with every other mode.
    period = best_pair(rows, anchor, limit, period)
    return period, result['lower'], 'certified grid bounds'


def best_pair(rows, anchor, limit, period):
    """Return the cheapest of `period` and the anchor's optimal pair schedules."""
    best = binary.cycle(rows, period)
    for j in range(len(rows)):
        if j == anchor:
            continue
        counts, cost, status = binary.search(rows[anchor], rows[j], limit=limit)
        word = [(anchor, j)[s] for s in binary.word(*counts)]
        c = binary.cycle(rows, word)
        if c < best:
            best, period = c, word
    return period


def main():
    p = ArgumentParser(description=__doc__, formatter_class=RawDescriptionHelpFormatter)
    p.add_argument('modes', metavar='duration,error', nargs='+', type=mode)
    p.add_argument('--z', type=rational, help='exponential base Z > 1')
    p.add_argument('--unit', type=int, help='positive duration unit for Z (default 1)')
    p.add_argument('--max-period', type=int, default=200,
                   help='two-mode search cutoff in blocks (default 200)')
    p.add_argument('--step', type=rational, help='state mesh for three or more modes, below min a')
    opt = p.parse_args()
    if opt.max_period < 1:
        p.error('--max-period must be positive')
    if opt.z is None and opt.unit is not None:
        p.error('use --unit with --z')
    unit = 1 if opt.unit is None else opt.unit
    if unit < 1 or (opt.z is not None and opt.z <= 1):
        p.error('use --unit >= 1 and --z > 1')
    modes, orig = [], []
    for k, m in enumerate(opt.modes):
        if m in modes:
            print(f'Ignoring duplicate entry at position {k+1}.')
            continue
        modes.append(m); orig.append(k)
    rows = []
    for n, e in modes:
        if opt.z is None:
            rows.append(binary.coefficients(n, e))
        else:
            if n % unit:
                p.error('each exponential duration must be an integer multiple of --unit')
            z = opt.z ** int(n/unit)
            rows.append((n, z-1, e*z, z-1))
    if opt.step is not None:
        if len(rows) < 3:
            p.error('--step applies to menus of at least three distinct modes')
        if not 0 < opt.step < min(row[1] for row in rows):
            p.error('--step must be positive and smaller than the smallest intercept a')
    stable = [(binary.base(i, i)[0], j) for j, i in enumerate(rows) if i[2] < 1]
    if not stable:
        print('Every schedule has infinite average cost. No mode is stable.')
        return
    fixed, anchor = min(stable)
    period, lower, status = choose(rows, anchor, opt.max_period, opt.step)
    cost = binary.cycle(rows, period)
    if cost > fixed or (lower is not None and lower > cost):
        raise ArithmeticError('inconsistent schedule bounds')
    print('Result:', status)
    if status == 'certified grid bounds':
        print('Note: best schedule found; not proved optimal. The optimum lies within the stated gap.')
    print('Repeat durations:', *(rows[i][0] for i in period))
    print('Input positions (from 1):', *(orig[i]+1 for i in period))
    with localcontext() as ctx:
        ctx.prec = 36
        alpha = Decimal(1)
        label = 'ordinary age'
        if opt.z is not None:
            # Preserve precision for rational bases extremely close to one.
            ctx.prec += max(0, -dec(opt.z-1).adjusted())
            alpha = dec(opt.z).ln()/unit
            print(f'alpha = log({opt.z})/{unit} (approximately {alpha:.12g})')
            label = 'alpha times exponential penalty'
        print(f'Best constant (duration {rows[anchor][0]}) approximately {dec(fixed)/alpha:.12g}')
        print(f'Repeating schedule cost approximately {dec(cost)/alpha:.12g}')
        print(f'Reduction against best constant approximately {dec(100*(1-cost/fixed)):.9g}%')
        if lower is not None:
            ctx.prec = 9
            ctx.rounding = ROUND_CEILING
            print(f'Optimality gap at most {dec(100*(cost/lower-1))}%')
        ctx.prec = 16
        if lower is not None:
            ctx.rounding = ROUND_FLOOR
            print(f'Lower bound on {label}: {dec(lower)}')
        ctx.rounding = ROUND_CEILING
        print(f'Upper bound on {label}: {dec(cost)}')


if __name__ == '__main__':
    main()
