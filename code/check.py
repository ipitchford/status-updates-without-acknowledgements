"""Exact checks on the reported five-code table. Run python3 code/check.py."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from fractions import Fraction as Q
from binary import coefficients, search, cycle, word, at, base
from itertools import product
from pathlib import Path
from math import log, inf
from rounding import LO,HI
from phase import p
import csv

def chk(ok):
    if not ok: raise ArithmeticError("verification failed")

def menu(z,errors):
    return [(25*k,z**k-1,errors[k]*z**k,z**k-1) for k in range(13,18)]

def direct(params,w):
    # Sum over all ages of past impulses in one full turn, then repeat.
    # No forward solution and no balanced-word optimisation here.
    v=0
    for t,i in enumerate(w):
        acc=0
        mult=1
        for k in range(1,len(w)+1):
            _,a,b,_=params[w[t-k]]
            acc+=a*mult
            mult*=b
        if mult>=1: return inf
        _,a,_,d=params[i]
        v+=d+a*acc/(1-mult)
    return v/sum(params[i][0] for i in w)

def main():
    # A perfect two-unit action and a critical one-unit action. The left
    # derivative at r=1 is strictly positive but vanishes in binary64.
    t=Q('3.4494897427831781')
    i=(2,t*t-1,0,t*t-1)
    j=(1,t-1,1,t-1)
    left=at(i,j,1,1)[1]
    chk(isinstance(left,Q) and 0<left<Q(1,10**16))
    chk(search(i,j)==((1,2),direct([i,j],[0,1,1]),'slope test'))
    chk(direct([i,j],[0,1,1])<direct([i,j],[0,1]))
    # Exact equality at a corner should keep the first optimal candidate.
    i=(1,1,0,3)
    j=(1,1,1,0)
    chk(at(i,j,1,1)[1]==0)
    chk(cycle([i,j],[0,1])==cycle([i,j],[0,1,1]))
    chk(search(i,j)==((1,1),direct([i,j],[0,1]),'slope test'))
    nom={k:Q(v,1000) for k,v in p.items()}
    data=Path(__file__).resolve().parents[1]/'data'
    data.mkdir(exist_ok=True)
    count=0
    with (data/'policies.csv').open('w',newline='') as fp:
        out=csv.writer(fp,lineterminator='\n')
        out.writerow(['z','alpha_approx','case','period','optimal_penalty','best_fixed','gain_percent','left_sign','right_sign'])
        for z0,k in [('1.081',14),('1.241',15),('1.358',16)]:
            z=Q(z0)
            alpha=log(float(z))/25
            for name,E in [('nominal',nom),('low',{k:Q(e,2000) for k,e in LO.items()}),('worst',{k:Q(e,2000) for k,e in HI.items()})]:
                P=menu(z,E)
                i,j=P[k-13:k-11]
                (l,m),C,status=search(i,j,limit=100)
                chk(status!='upper only')
                w=word(l,m)
                chk(C==direct([i,j],w)==cycle([i,j],w))
                if l*m:
                    y,L,U=at(i,j,l,m)
                    chk(y==C and L<=0<=U)
                    signs=[(u>0)-(u<0) for u in (L,U)]
                else: signs=['','']
                B=min(cycle(P,[h]) for h in range(5))
                row=[z0,format(alpha,'.12g'),name,' '.join(str(25*(k+v)) for v in w),format(float(C)/alpha,'.12g'),format(float(B)/alpha,'.12g'),format(100*float((B-C)/B),'.9g'),*signs]
                out.writerow(row)
                print(*row)
                if name=='nominal':
                    chk(l==m==1)
                    for n in range(1,6):
                        for w in product(range(5),repeat=n):
                            chk(cycle(P,w)>=C)
                            count+=1
                    for n in range(1,10):
                        for h in range(1,n+1):
                            y=at(i,j,n-h,h)[0]
                            chk(y==direct([i,j],word(n-h,h)))
                            for w in product((0,1),repeat=n):
                                if sum(w)==h: chk(y<=cycle([i,j],w))
    print(count, 'full-menu short words checked.')
    A=[coefficients(25*k,nom[k]) for k in range(13,18)]
    chk(all(base(A[1],v)[1]>=0 and base(A[1],v)[2]>=0 for v in A))
    print('Ordinary value',base(A[1],A[1])[0])
    # One exponent represented exactly by consecutive partial sums bounding exp(1/8).
    # Interval propagation is in the companion script benchmarks.py.
    for z0 in ['1.08','1.24','1.36']:
        params=menu(Q(z0),nom)
        for i,j in product(params,repeat=2):
            if i[2]>=1: continue
            for l in range(1,6):
                for m in range(1,5):
                    y=at(i,j,l,m)[0]
                    chk(y==direct([i,j],word(l,m)))
    print('Mixed expanding and stable recurrence comparisons passed.')
if __name__=='__main__': main()
