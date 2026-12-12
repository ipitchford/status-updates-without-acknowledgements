#!/usr/bin/env python3
"""Certified deterministic scheduling for a finite rational affine menu.

Run `python3 code/grid.py` from the research folder for the five-code example.
Use `--step 1/16` (for example) for a different grid.  Standard library only.
To reuse the solver call solve(rows, step) with rows (n, a, b, d), where
F(x) = a + b*x, running cost = d + a*x and elapsed time = n.
Use integers, fractions or decimal strings, never binary floating point.
The returned bounds are in the units of running cost per unit time.
For exponential age in this example they must be divided by log(z)/25.
"""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import lcm


def rat(x):
    if isinstance(x, float):
        raise TypeError("use a Fraction or decimal string for exact inputs")
    return Q(x)


def check(flag, message):
    if not flag:
        raise ArithmeticError(message)


def closed_cost(rows, word):
    """Periodic steady state and cost in the original, unrounded model."""
    u, v = Q(0), Q(1)
    for i in word:
        _, a, b, _ = rows[i]
        u, v = a+b*u, b*v
    check(v < 1, "lifted word must have multiplier < 1")
    x = start = u/(1-v)
    cost = time = Q(0)
    for i in word:
        n, a, b, d = rows[i]
        time += n
        cost += d+a*x
        x = a+b*x
    check(x == start, "periodicity")
    return cost/time, v


def build(rows, step, upper):
    # An edge rounding down onto the cap must have x >= r_i, except
    # possibly when both x=r_i and F_i(x)=H. Strict enlargement excludes
    # equality. Hence overflow always has stage ratio above the incumbent.
    cap = Q(0)
    for n, a, b, d in rows:
        r = max(Q(0), (n*upper-d)/a)
        cap = max(cap, r, a+b*r)
    top = cap//step + 1
    # Arithmetic graph in units of 'step'. Clear all cost/time denominators
    # with the same integer so every cycle ratio is unchanged.
    scale = lcm(*(v.denominator for n,a,b,d in rows for v in (n,d,step*a)))
    modes = []
    for n, a, b, d in rows:
        s = lcm((a/step).denominator, b.denominator)
        modes.append((int(s*a/step), int(s*b), s, int(scale*d),
                      int(scale*step*a), int(scale*n)))
    graph = []
    for y in range(top+1):
        graph.append([(min(top,(A+B*y)//S),D+C*y,N) for A,B,S,D,C,N in modes])
    return graph


def negative_cycle(graph, policy, start, value):
    """Look for a negative reduced-cost cycle in a successor forest."""
    seen = [-1]*len(graph)
    for root in start:
        x = root
        while policy[x] is not None and seen[x] == -1:
            seen[x] = root
            x = graph[x][policy[x]][0]
        if seen[x] != root or policy[x] is None:
            continue
        y = x
        path = []
        cost = time = 0
        while True:
            path.append((y, policy[y]))
            y, c, t = graph[y][policy[y]]
            cost += c
            time += t
            if y == x:
                break
        if cost*value.denominator < time*value.numerator:
            return path, Q(cost,time)
    return None


def best_cycle(graph, upper):
    """Exact ratio improvement. Stop only with both primal and dual witnesses.

    Pull Bellman-Ford labels backwards from zero. Check the induced
    successor forest for a negative cycle after 1,2,4,... sweeps.
    Each improvement goes to a strictly smaller simple-cycle ratio.
    """
    # The constant policy giving 'upper' may only be an upper bound
    # for the rounded graph. Initialise with an actual grid self-loop.
    value, x, i = min((Q(c,t),x,i) for x,edges in enumerate(graph)
                      for i,(y,c,t) in enumerate(edges) if y == x)
    check(value <= upper, "stable constant provides a grid self-loop")
    path = [(x,i)]
    rounds = 0
    while True:
        rounds += 1
        den, num = value.denominator, value.numerator
        label = [0]*len(graph)
        policy = [None]*len(graph)
        sweep = 0
        while True:
            sweep += 1
            changed = []
            for x, edges in enumerate(graph):
                v = label[x]
                for i, (y, c, t) in enumerate(edges):
                    z = label[y]+den*c-num*t
                    if z < v:
                        v = z
                        policy[x] = i
                if v < label[x]:
                    changed.append(x)
                    label[x] = v
            if not changed:
                # The inequalities sum to a lower bound on every cycle.
                check(all(label[x] <= label[y]+den*c-num*t
                          for x,edges in enumerate(graph) for y,c,t in edges),
                      "dual inequality")
                check(all(graph[x][i][0] == path[(j+1)%len(path)][0]
                          for j,(x,i) in enumerate(path)), "cycle edges")
                check(sum(den*graph[x][i][1]-num*graph[x][i][2]
                          for x,i in path)==0, "primal cycle ratio")
                return value, path, rounds
            if sweep & (sweep-1) == 0 or sweep >= len(graph):
                result = negative_cycle(graph, policy, changed, value)
                if result:
                    path, value = result
                    break


def solve(rows, step):
    rows = [tuple(map(rat,row)) for row in rows]
    step = rat(step)
    if not rows or not all(n>0 and a>0 and b>=0 and d>=0 for n,a,b,d in rows):
        raise ValueError("require a nonempty menu with n,a>0 and b,d>=0")
    amin = min(a for _,a,_,_ in rows)
    if not 0 < step < amin:
        raise ValueError("require 0 < step < min a")
    choices = [(d+a*a/(1-b))/n for n,a,b,d in rows if b<1]
    if not choices:
        raise ValueError("no stable mode, so every schedule has infinite average")
    constant = min(choices)
    graph = build(rows,step,constant)
    lower, path, rounds = best_cycle(graph,constant)
    # The cap is artificial. Verify its absence and every floor operation
    # on the entire winning cycle directly in rational arithmetic.
    gamma = amin/(amin-step)
    for x,i in path:
        y = graph[x][i][0]
        _,a,b,_ = rows[i]
        check((a+b*step*x)//step == y, "cap active")
        check(a+b*gamma*step*x <= gamma*step*y, "lifting inequality")
    word = [i for x,i in path]
    lifted, product = closed_cost(rows,word)
    check(lower <= lifted <= gamma*lower, "lifting bound")
    return dict(lower=lower, lifted=lifted, constant=constant,
                upper=min(lifted,constant), gamma=gamma, multiplier=product,
                word=word, states=[x*step for x,i in path], size=len(graph),
                cap=(len(graph)-1)*step, rounds=rounds)


def table_certificate(rows):
    """A separate, exact optimality proof for Table I at z=34/25.

    The potential is bounded on [220, infinity). On each of its affine
    pieces, every Bellman residual is concave. Beyond its last breakpoint
    each residual increases. Exact endpoint tests therefore suffice.
    """
    lo, cap = Q(220), Q(650)
    x = rows[0][1]
    for _ in range(3):
        x = min(a+b*x for _,a,b,_ in rows)
    check(x >= lo and min(a+b*lo for _,a,b,_ in rows) >= lo,
          "entry and invariance of the ray")
    value, product = closed_cost(rows,[3,4])
    def pull(i, line):
        n,a,b,d = rows[i]
        p,q = line
        return a+b*p, d+p*a+q-n*value
    first = ((rows[3][1]+rows[3][2]*rows[4][1])/(1-product),Q(0))
    second = pull(4,first)
    check(pull(3,second)==first, "cyclic Bellman lines")
    third = pull(4,second)
    lines = [first,second,third,(Q(0),third[0]*cap+third[1])]
    knots = [lo]
    for (p,q),(r,s) in zip(lines,lines[1:]):
        check(p > r and (s-q)/(p-r) > knots[-1],"ordered lower envelope")
        knots.append((s-q)/(p-r))
    def potential(x):
        return min(p*x+q for p,q in lines)
    for x in knots:
        for n,a,b,d in rows:
            check(d+a*x-n*value+potential(a+b*x) >= potential(x),
                  "Bellman lower bound")
    return value,knots


def demo(step):
    # Wegener and Jorswieck, arXiv:2608.02231, Table I. Take the printed
    # proportions as parameters. No inference about raw transmission counts.
    z = Q(34,25)
    rows = [(25*k, z**k-1, z**k*e/1000, z**k-1)
            for k,e in zip(range(13,18),(220,70,16,4,1))]
    result = solve(rows,step)
    def dec(x):
        return Decimal(x.numerator)/Decimal(x.denominator)
    with localcontext() as ctx:
        ctx.prec = 38
        alpha = dec(z).ln()/25
        print("Table I, arXiv:2608.02231. All five actions retained.")
        print("z =", z, "and alpha = log(z)/25, approximately", f"{alpha:.14f}")
        print("step", step, "cap", result['cap'], "vertices", result['size'],
              "edges", len(rows)*result['size'], "ratio solves", result['rounds'])
        print("cycle states", *(str(x) for x in result['states']))
        print("cycle durations", *(rows[i][0] for i in result['word']))
        print("multiplier", f"{dec(result['multiplier']):.14f}")
        for key in ('lower','lifted','constant'):
            x = result[key]
            print(key, "exact scaled cost", x)
            print(key, "approximate scaled cost", f"{dec(x):.12f}",
                  "exponential age", f"{dec(x)/alpha:.10f}")
        print("relative gap (upper/lower - 1), approximately",
              f"{100*dec(result['upper']/result['lower']-1):.9f}%")
        print("a priori gap factor",result['gamma'])
        print("All graph inequalities, cycle equalities and lifting checks passed.")
        value,knots = table_certificate(rows)
        check(result['lower'] <= value <= result['upper'], "independent comparison")
        print()
        print("Independent four-line certificate at the same z")
        print("Test points", *(f"{dec(x):.12f}" for x in knots))
        print("All 20 exact Bellman inequalities passed on the invariant ray.")
        print("Alternating 400 and 425 is optimal. Scaled cost =", value)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--step',type=Q,default=Q(1,8))
    demo(parser.parse_args().step)
