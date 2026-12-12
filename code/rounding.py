#!/usr/bin/env python3
"""Uniform rounding sensitivity for the entire five-mode phase diagram.

Run python3 code/rounding.py from the research directory.  Uses phase.py
and the Python standard library.  Rates range independently over the closed
interval of half a last printed decimal either way.  This is a deterministic
stress test, not a confidence region for the underlying simulation.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from phase import Poly, Z, A, Q, K, check, positive, isolate, decimal
from decimal import localcontext
from pathlib import Path
from itertools import combinations_with_replacement
import csv

# 2000 times each endpoint probability, so all polynomials are integral.
M=2000
LO=dict(zip(K,[430,130,31,7,1]))
HI=dict(zip(K,[450,150,33,9,3]))
X={k:M*A[k] for k in K}
edges=[Q(1),Q("1.11"),Q("1.27"),Q("1.40"),Q("1.57")]
def D(k,v):
    return M-v*Z[k]

def robust_short(i):
    # Use the smallest possible Δb and the smallest of all lower states.
    da,db=A[i]-A[i+1], LO[i]*Z[i]-HI[i+1]*Z[i+1]
    yield 'multiplier',db
    for t in range(i,18):
        ell=X[t]+LO[t]*Z[t]*A[i]
        yield f'slope {t}', M**2*da+db*ell
        yield f'value {t}', (i*(M**2*da*(M+2*ell)+db*ell*ell)
                             +M**2*A[i]*(M+ell))

def robust_long(j):
    actions=range(j-1,18)
    for t in actions:
        yield f'stable {t}',D(t,HI[t])
    # The box of possible fixed points is bounded by these endpoint values.
    points=[(t,u[t]) for t in actions for u in (LO,HI)]
    dj=D(j,HI[j])
    for i in range(j+1,18):
        da,db=A[i]-A[j],LO[i]*Z[i]-HI[j]*Z[j]
        for (s,v),(t,w) in combinations_with_replacement(points,2):
            ds,dt=D(s,v),D(t,w)
            base=ds*dt
            corners=M*da*(base+X[s]*dt+X[t]*ds)+db*X[s]*X[t]
            yield (f'corner {i} {(s,v)} {(t,w)}',
                   j*dj*corners-(i-j)*X[j]*(dj+X[j])*base)

def residual(i,j,v,w):
    """M*j*D(j,w)^2 times the residual of one i among j actions."""
    di,dj=D(i,v),D(j,w)
    return (j*(X[i]*dj*(dj+2*X[j])-di*X[j]*X[j])
            -i*X[j]*(dj+X[j])*dj)

def controls(i,j):
    """Twice the tensor Bernstein controls, degrees 1 and 2 in error rates."""
    for v in [LO[i],HI[i]]:
        P,H,T=[residual(i,j,v,w) for w in [LO[j],(LO[j]+HI[j])//2,HI[j]]]
        yield from [2*P,4*H-P-T,2*T]

def slope(P,power=25):
    """Same sign as d/dz[P(z)/(z^power (z-1)^2)] on z>1."""
    dp=Poly(k*c for k,c in enumerate(P) if k)
    return Poly([0,-1,1])*dp-Poly([-power,power+2])*P

def cert_pair(i,j,l,r,power=25):
    sign=1 if i<j else -1
    for P in controls(i,j):
        # With l=1, the factor (z-1)^2 is removed by taking the limit.
        if l==1:
            check(P.sign(1)==0 and sum(k*c for k,c in enumerate(P))==0,
                  'expected double zero')
            left=sum(k*(k-1)*c for k,c in enumerate(P))
        else:
            left=P.sign(l)
        check(sign*left<0 and sign*P.sign(r)>0,'crossing')
        yield 'normalised derivative',sign*slope(P,power)
    # For i < j this certifies dR_{i|j}/dm_j < 0 at a root using m_j >= a_j.
    # For i > j the same sign follows immediately from i*a_j < j*a_i.
    if i<j:
        yield 'root monotonicity',i*A[j]*A[j]-2*Z[j]*(i*A[j]-j*A[i])

def main():
    tests=[]
    for i,l in zip((13,14,15),edges):
        for tag,P in robust_short(i):
            tests.append((f'short {i} {tag}',P,l,edges[-1]))
    for j,l,r in zip((15,16),edges,edges[1:]):
        for tag,P in robust_long(j):
            tests.append((f'long {j} {tag}',P,l,r))
    for i,j in zip(range(13,17),range(14,18)):
        tests.append((f'b{i}>b{j}',LO[i]*Z[i]-HI[j]*Z[j],edges[0],edges[-1]))
    tests.append(('last mode divergent',-D(17,LO[17]),edges[-1],Q(2)))
    for k,l,r in zip((14,15,16),edges,edges[1:]):
        for i,j in [(k,k+1),(k+1,k)]:
            tests.append((f'stable {j}',D(j,HI[j]),l,r))
            for tag,P in cert_pair(i,j,l,r):
                tests.append((f'{i}|{j} {tag}',P,l,r))
    for P in controls(16,17):
        tests.append(('tail constant 425',P,edges[-2],edges[-1]))
    count=sum(positive(P,l,r,tag) for tag,P,l,r in tests)
    print(f'{len(tests)} box tests passed on {count} intervals.')
    rows=[]
    for k,l,r in zip((14,15,16),edges,edges[1:]):
        for label,i,j in [('enter mixture',k+1,k),('exit mixture',k,k+1)]:
            brackets=[]
            for u,v in [(HI,LO),(LO,HI)]:
                rates={k:u[k],k+1:v[k+1]}
                P=residual(i,j,rates[i],rates[j])
                brackets.append(isolate(P,l,r))
            rows.append((f'{25*k}/{25*(k+1)} {label}',*brackets))
        # Empty intersection of the open windows across the rounding box.
        check(rows[-1][1][1]<rows[-2][2][0],'possibly shared window')
    rows.append(('divergence',*(isolate(D(17,u[17]),edges[-2],edges[-1])
                               for u in (HI,LO))))
    data=Path(__file__).resolve().parents[1]/'data'
    data.mkdir(parents=True,exist_ok=True)
    with (data/'rounding.csv').open('w',newline='') as f, localcontext() as ctx:
        ctx.prec=44
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['boundary','z_min_lower','z_min_upper','z_max_lower','z_max_upper',
                      'alpha_min_approx','alpha_max_approx'])
        for label,(a,b),(c,d) in rows:
            check(b<c,'ordered extrema')
            bounds=[format(decimal(z),'.20f') for z in (a,b,c,d)]
            alphas=[format(decimal(z).ln()/25,'.17f') for z in ((a+b)/2,(c+d)/2)]
            print(label,*alphas)
            out.writerow([label,*bounds,*alphas])

if __name__=='__main__':
    main()
