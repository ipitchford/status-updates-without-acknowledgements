#!/usr/bin/env python3
"""Verify maximum fractional improvement over the best constant in Table I.

Run python3 code/gain.py from the research directory.  Requires phase.py.
All bounds on z and gain use integers or rational numbers, no floating-point
optimisation or simulation.  See phase-proof.md for the tangent argument.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from phase import A,B,D,X,Q,Poly,edges,isolate,positive,check,decimal,endpoint
from decimal import localcontext
from pathlib import Path
from math import comb
import csv

def der(P):
    return Poly(k*c for k,c in enumerate(P) if k)

def range_bound(P,l,r):
    """Exact interval enclosure of a polynomial using its Taylor coefficients."""
    lower=upper=Q(0)
    # Expand around l. P(l+s) is evaluated for 0 <= s <= r-l.
    T=[Q(0)]*len(P)
    powers=[l**k for k in range(len(P))]
    for k,c in enumerate(P):
        if c:
            for j in range(k+1):
                T[j]+=c*comb(k,j)*powers[k-j]
    for j,v in enumerate(T):
        w=v*(r-l)**j
        lower+=min(w,0) if j else w
        upper+=max(w,0) if j else w
    return lower,upper

def verify(i,l,r,margin):
    j=i+1
    outer_l=isolate(endpoint(j,i),l,r)[0]
    outer_r=isolate(endpoint(i,j),l,r)[1]
    K={k:X[k]*(D[k]+X[k]) for k in [i,j]}
    crossing=j*K[i]*D[j]-i*K[j]*D[i]
    lo,hi=isolate(crossing,l,r)
    check(outer_l<lo<hi<outer_r and crossing.sign(hi)>0,'crossing')
    W=10**6-B[i]*B[j]
    Z=X[i]*D[j]-X[j]*D[i]
    H=(X[i]+X[j])*W+2000*X[i]*X[j]+B[j]*X[i]*X[i]+B[i]*X[j]*X[j]
    for h,left,right in [(i,outer_l,hi),(j,lo,outer_r)]:
        # Alternating ratio / constant-h ratio is N/T.
        N=h*H*D[h]
        T=(i+j)*W*K[h]
        shape=der(N)*T-N*der(T)
        positive(-shape if h==i else shape,left,right,'alternating shape')
        # Each outer tangent endpoint has cost strictly above the
        # constant-h cost times (1-margin).
        for k in [i,j]:
            U=K[k]*W*W-1000*B[k]*Z*Z
            V=k*D[k]*W*W
            P=margin.denominator*h*D[h]*U
            P-=(margin.denominator-margin.numerator)*K[h]*V
            positive(P,left,right,'outer tangent')
    # At the crossing either constant serves as the denominator.
    nlo,nhi=range_bound(N,lo,hi)
    tlo,thi=range_bound(T,lo,hi)
    check(tlo>0 and nlo>0,'positive ratio')
    low,high=1-nhi/tlo,1-nlo/thi
    check(low>margin and high-low<Q(1,10**16),'strict tie maximum')
    # The globally best fixed policy must also be the cheaper of the pair
    # at the crossing. This follows from strict deletion; check independently.
    for k in range(13,18):
        if k in [i,j]:
            continue
        # D[k] <= 0 is already divergent; a positive comparison polynomial
        # remains sufficient even if one passes through zero.
        P=h*D[h]*X[k]*(D[k]+X[k])-k*D[k]*K[h]
        positive(P,lo,hi,'other constant at crossing')
    return lo,hi,low,high

def main():
    data=Path(__file__).resolve().parents[1]/'data'
    data.mkdir(parents=True,exist_ok=True)
    previous=Q(0)
    with (data/'gain.csv').open('w',newline='') as f, localcontext() as ctx:
        ctx.prec=44
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['alternating_lengths','z_lower','z_upper','alpha_approx',
                      'gain_percent_lower','gain_percent_upper'])
        for i,l,r,M in zip((14,15,16),edges,edges[1:],('0.00130','0.00980','0.02107')):
            lo,hi,low,high=verify(i,l,r,Q(M))
            check(previous<low,'sorted gains')
            previous=high
            # Enclose percent gain by directed integer rounding.
            scale=10**12
            bounds=[format(decimal(Q(c,scale)),'.12f') for c in
                    (int(low*100*scale),int(high*100*scale)+1)]
            alpha=decimal((lo+hi)/2).ln()/25
            row=[f'{25*i}/{25*(i+1)}',format(decimal(lo),'.20f'),
                 format(decimal(hi),'.20f'),format(alpha,'.17f'),*bounds]
            out.writerow(row)
            print(*row)

if __name__=='__main__':
    main()
