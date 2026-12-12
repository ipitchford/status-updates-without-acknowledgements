#!/usr/bin/env python3
"""Verify the phase diagram for Table I of arXiv:2608.02231.

Run python3 code/phase.py from the research directory.  Standard library only.
All sign tests and brackets use integers or rational numbers. Decimal logs
only render the conversion from z to alpha for readers.  The input is the
printed codebook, not unrounded simulation counts.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from pathlib import Path
from math import comb
import csv

class Poly(tuple):
    """Integer polynomials with coefficients ordered by increasing degree."""
    def __new__(cls, raw):
        seq = list(raw)
        while len(seq) > 1 and seq[-1] == 0:
            seq.pop()
        return tuple.__new__(cls, seq)
    def __add__(self, other):
        other = as_poly(other)
        c = [0] * max(len(self),len(other))
        for row in (self, other):
            for i,v in enumerate(row):
                c[i] += v
        return Poly(c)
    __radd__ = __add__
    def __neg__(self):
        return Poly(-v for v in self)
    def __sub__(self,other):
        return self + (-other)
    def __rsub__(self,other):
        return other + (-self)
    def __mul__(self,other):
        other = as_poly(other)
        c = [0] * (len(self)+len(other)-1)
        for i,v in enumerate(self):
            if v:
                for j,w in enumerate(other):
                    c[i+j] += v*w
        return Poly(c)
    __rmul__ = __mul__
    def sign(self,x):
        # Evaluate denominator^degree * P(numerator / denominator).
        num, den = x.numerator,x.denominator
        s, scale = self[-1], 1
        for c in self[-2::-1]:
            scale *= den
            s = s*num + c*scale
        return (s>0)-(s<0)

def as_poly(v):
    return v if isinstance(v,Poly) else Poly([v])

def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def transformed(P,l,r):
    """Coefficients of D^d(1+t)^d P((l+r*t)/(1+t)), D clears l and r."""
    d = len(P)-1
    D = l.denominator*r.denominator
    left,right = int(l*D),int(r*D)
    # Taylor coefficients at l, then homogeneous expansion in t/(1+t).
    c = [0]*(d+1)
    for k,a in enumerate(P):
        if a:
            for j in range(k+1):
                c[j] += a*comb(k,j)*left**(k-j)*D**(d-k)
    h = [0]*(d+1)
    for j,w in enumerate(c):
        if w:
            scale = w*(right-left)**j
            for k in range(j,d+1):
                h[k] += scale*comb(d-j,k-j)
    return h

def variation(P,l,r):
    coeff = transformed(P,l,r)
    s = [1 if v>0 else -1 for v in coeff if v]
    check(s,"zero polynomial")
    return sum(i!=j for i,j in zip(s,s[1:]))

def positive(P,l,r,name,depth=0):
    """Prove positivity on [l,r] with an allowed zero at z=1."""
    check((l==1 or P.sign(l)>0) and P.sign(r)>0,(name,l,r))
    if variation(P,l,r)==0:
        return 1
    check(depth < 30, (name,"subdivision limit"))
    mid = (l+r)/2
    return positive(P,l,mid,name,depth+1)+positive(P,mid,r,name,depth+1)

def isolate(P,l,r):
    """Prove exactly one sign-changing root in (l,r), then bracket it."""
    direction = P.sign(r)
    check(direction!=0 and P.sign((l*1000000+r)/1000001)==-direction,
          ("orientation",l,r))
    check(variation(P,l,r)==1,("variation",l,r))
    den = 10**20
    a,b = int(l*den),int(r*den)
    while b-a>1:
        mid = (a+b)//2
        if P.sign(Q(mid,den))==direction:
            b = mid
        else:
            a = mid
    lo,hi = Q(a,den),Q(b,den)
    check(l<lo<hi<r and P.sign(lo)==-direction and P.sign(hi)==direction,
          ("isolation",lo,hi))
    return lo,hi

K = range(13,18)
# Each duration is 25*k.  B=1000*b, D=1000*(1-b), X=1000*a.
p = dict(zip(K,[220,70,16,4,1]))
Z = {k:Poly([0]*k+[1]) for k in K}
A = {k:Z[k]-1 for k in K}
B = {k:p[k]*Z[k] for k in K}
D = {k:1000-B[k] for k in K}
X = {k:1000*A[k] for k in K}
edges = [Q(1),Q("1.10"),Q("1.26"),Q("1.40"),Q("1.51")]

def short_tests(i):
    """Delete i in favour of i+1 on the remaining menu i,...,17."""
    da,db = A[i]-A[i+1], B[i]-B[i+1]
    yield 'multiplier',db
    for t in range(i,18):
        # L0 = min_t ell / 1000, a lower bound on the stable fixed points.
        ell = X[t]+B[t]*A[i]
        yield f'slope {t}', 10**6*da+db*ell
        yield f'value {t}', (i*(10**6*da*(1000+2*ell)+db*ell*ell)
                             +10**6*A[i]*(1000+ell))

def long_tests(j):
    """Delete i>j in favour of j when only j-1,...,17 remain."""
    for t in range(j-1,18):
        yield f'stability {t}', D[t]
    for i in range(j+1,18):
        da,db = A[i]-A[j], B[i]-B[j]
        for s in range(j-1,18):
            for t in range(s,18):
                base = D[s]*D[t]
                xy = X[s]*X[t]
                corners = 1000*da*(base+X[s]*D[t]+X[t]*D[s])+db*xy
                yield (f'corner {i} {s} {t}',
                       j*D[j]*corners-(i-j)*X[j]*(D[j]+X[j])*base)

def endpoint(i,j):
    """1000*j*D[j]^2 times the residual of one i among j actions."""
    return (j*(X[i]*D[j]*(D[j]+2*X[j])-D[i]*X[j]*X[j])
            -i*X[j]*(D[j]+X[j])*D[j])

def decimal(x):
    return Decimal(x.numerator)/Decimal(x.denominator)

def main():
    tests = []
    for i,l in zip(range(13,17),edges):
        for tag,P in short_tests(i):
            tests.append((f'delete short {i} {tag}',P,l,edges[-1]))
    for j,l,r in zip((15,16),edges,edges[1:]):
        for tag,P in long_tests(j):
            tests.append((f'delete long above {j} {tag}',P,l,r))
    for k in K:
        for j in K:
            if k<j:
                tests.append((f'multiplier ordering {k} {j}',B[k]-B[j],edges[0],edges[-1]))
    for i,l,r in zip((14,15,16),edges,edges[1:]):
        for k in (i,i+1):
            tests.append((f'pair stability {k}',D[k],l,r))
    count = sum(positive(P,l,r,tag) for tag,P,l,r in tests)
    print(f'{len(tests)} positive-polynomial checks passed on {count} intervals.')
    roots = []
    for i,l,r in zip((14,15,16),edges,edges[1:]):
        P = endpoint(i+1,i)
        T = endpoint(i,i+1)
        check(P.sign(r)==-1 and T.sign(r)==1,"endpoint sign")
        low = isolate(P,l,r)
        high = isolate(T,l,r)
        check(low[1]<high[0],"ordered transitions")
        roots.extend([(f'{25*i} to mixed {25*i}/{25*(i+1)}',*low),
                      (f'mixed {25*i}/{25*(i+1)} to {25*(i+1)}',*high)])
    roots.append(('425 to divergent',*isolate(D[17],edges[-2],edges[-1])))
    data = Path(__file__).resolve().parents[1]/'data'
    data.mkdir(parents=True,exist_ok=True)
    with (data/'phase.csv').open('w',newline='') as f, localcontext() as ctx:
        ctx.prec=44
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['transition','z_lower_exact','z_upper_exact','alpha_approx'])
        for label,lo,hi in roots:
            alpha=decimal((lo+hi)/2).ln()/25
            line=[label,format(decimal(lo),'.20f'),format(decimal(hi),'.20f'),format(alpha,'.17f')]
            out.writerow(line)
            print(*line)
    print('All 7 roots isolated. z bounds are exact. alpha values are rounded for display.')

if __name__=='__main__':
    main()
