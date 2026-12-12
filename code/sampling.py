"""Conditional simultaneous confidence set and full phase certificate.
Assume nearest rounding of five fixed-size binomial sample proportions.
Run as a standalone script. Uses rounding.py with new endpoints in this process.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from fractions import Fraction as Q
from decimal import localcontext
from math import comb
from itertools import product
from pathlib import Path
import csv
import rounding as r
from phase import K, positive, isolate, check, decimal
from binary import search, word, cycle, coefficients, base

N=200000
lower={13:42520,14:12710,15:2956,16:632,17:74}
upper={13:45492,14:15312,15:3452,16:982,17:350}
# Exact possible counts, inclusive for both directions of rounding ties
low_count=(43000,13000,3100,700,100)
high_count=(45000,15000,3300,900,300)

def tail(k,p,right):
    # p/N is the candidate probability. Sum outward from count k.
    ratio=Q((N-k)*p,(k+1)*(N-p)) if right else Q(k*(N-p),(N-k+1)*p)
    check(0<ratio<1,'geometric bound')
    a=comb(N,k)*p**k*(N-p)**(N-k)*ratio.denominator
    b=N**N*(ratio.denominator-ratio.numerator)
    check(a*200<b,'tail too large')
    return (10**9*a+b-1)//b

def certify(a,b,c,d,v,w):
    r.M=N
    r.X={k:N*r.A[k] for k in K}
    r.LO={**lower,15:a,16:c}
    r.HI={**upper,15:b,16:d}
    cuts=list(map(Q,['1','1.12',v,w,'1.61']))
    count=0
    def test(group,l,h):
        nonlocal count
        for tag,P in group:
            positive(P,l,h,tag)
            count+=1
    for i,l in zip((13,14,15),cuts):
        test(r.robust_short(i),l,cuts[-1])
    for j,l,h in zip((15,16),cuts,cuts[1:]):
        test(r.robust_long(j),l,h)
    for i in range(13,17):
        test([('ordered',r.LO[i]*r.Z[i]-r.HI[i+1]*r.Z[i+1])],cuts[0],cuts[-1])
    test([('last unstable',-r.D(17,r.LO[17]))],cuts[-1],Q(2))
    ends=[]
    for k,l,h in zip((14,15,16),cuts,cuts[1:]):
        for i,j in [(k+1,k),(k,k+1)]:
            test([('stable',r.D(j,r.HI[j]))],l,h)
            test(r.cert_pair(i,j,l,h,26 if (i,j)==(16,17) else 25),l,h)
            brackets=[]
            for u,t in [(r.HI,r.LO),(r.LO,r.HI)]:
                rates={k:u[k],k+1:t[k+1]}
                P=r.residual(i,j,rates[i],rates[j])
                brackets.append(isolate(P,l,h))
            ends.append(brackets)
    test([('late fixed',P) for P in r.controls(16,17)],cuts[3],cuts[4])
    ends.append([isolate(r.D(17,u[17]),cuts[3],cuts[4]) for u in (r.HI,r.LO)])
    print('box',a,b,c,d,v,w,'passed',count,'sign tests')
    return ends

def main():
    for i,l,h in zip(K,low_count,high_count):
        print('mode',25*i,'rates',lower[i]/N,upper[i]/N,
              'tail upper bounds in billionths',tail(l,lower[i],True),tail(h,upper[i],False))
    parts=[]
    for a,b in [(2956,3204),(3204,3452)]:
        for c,d,w in [(632,720,'1.42'),(720,806,'1.41'),(806,898,'1.40'),(898,982,'1.39')]:
            v='1.269' if a==3204 else ('1.270' if d<=806 else '1.280')
            parts.append(certify(a,b,c,d,v,w))
    f=Path(__file__).resolve().parents[1]/'data'/'sampling.csv'
    with f.open('w',newline='') as fp, localcontext() as ctx:
        ctx.prec=44
        out=csv.writer(fp,lineterminator='\n')
        out.writerow(['boundary','z_min_lower','z_min_upper','z_max_lower','z_max_upper',
                      'alpha_min_approx','alpha_max_approx'])
        bounds=[]
        for t,group in enumerate(zip(*parts)):
            label='divergence' if t==6 else str(350+25*(t//2))+' '+('exit' if t%2 else 'enter')
            a,b=min(item[0] for item in group)
            c,d=max(item[1] for item in group)
            bounds.append((a,d))
            vals=[format(decimal(x),'.20f') for x in (a,b,c,d)]
            alphas=[format(decimal(x).ln()/25,'.17f') for x in ((a+b)/2,(c+d)/2)]
            print(label,*alphas)
            out.writerow([label,*vals,*alphas])
    check(bounds[1][1]<Q('1.13')<Q('1.14')<bounds[2][0],'fixed 375')
    # exp(1/8) lies strictly between 1.13 and 1.14 by the same Taylor tail.
    from math import factorial
    y=sum(Q(1,8)**k/factorial(k) for k in range(6))
    check(Q('1.13')<y and y+Q(1,8)**6/factorial(6)/(1-Q(1,56))<Q('1.14'),'375 exponent')
    for i in (13,15,16,17):
        for lo,hi in product((lower,upper), repeat=2):
            J,g,R=base(coefficients(350,Q(lo[14],N)),coefficients(25*i,Q(hi[i],N)))
            check(g>=0 and R>=0,'ordinary robust 350')
    print('All ordinary corner signs passed. Fixed 375 at alpha=0.005 passed.')
    # At the upper corner, at z=1.358, only 400 and 425 remain.
    z=Q('1.358')
    table=[(25*i,z**i-1,z**i*upper[i]/N,z**i-1) for i in K]
    (l,m),C,status=search(table[3],table[4])
    check(status!='upper only' and C==cycle(table[3:],word(l,m)),'upper corner')
    check((l,m)==(0,1),'expect 425 only')
    for mode in table:
        J,g,R=base(table[4],mode)
        check(R>=0 and g>=0,'direct common sign 425')
    best=min(cycle(table,[i]) for i in range(5))
    from math import log
    print('Upper corner at 1.358',status,[400+25*i for i in word(l,m)],
          'penalties',float(C)*25/log(1.358),float(best)*25/log(1.358))
    for period in [[3,4],[3,4,3,4,4],[4]]:
        print('worst penalty', [table[i][0] for i in period],float(cycle(table,period))*25/log(1.358))
if __name__=='__main__': main()
