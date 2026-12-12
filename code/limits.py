"""Recompute the sharp bounds and check identities by exact rational arithmetic."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from fractions import Fraction as Q
from math import factorial, prod
from itertools import product
from decimal import Decimal, localcontext
from binary import cycle,coefficients,base

def require(condition):
    if not condition: raise ArithmeticError("ceiling check failed")

def best(e,time,extra):
    """Maximise (1-e**k)/(time+k*extra), using diminishing increments."""
    if not 0<=e<1 or min(time,extra)<=0: raise ValueError()
    def past(k):
        return e**k*(extra+(1-e)*(time+k*extra))<=extra
    i,j=0,1
    while not past(j): i,j=j,2*j
    while j>i+1:
        k=(i+j)//2
        if past(k): j=k
        else: i=k
    return j,(1-e**j)/(time+j*extra)

def ordinary(e):
    S=2/(3-e)
    L=Q(2,3)
    l=(1-e)*S
    k,r=best(e,L,l)
    g=(S-L)**2*r
    return k,g,l,L,S

def exponential(B):
    k,v=best(B,Q(1),Q(1))
    q=Decimal((1-B).numerator)/Decimal((1-B).denominator)
    return k,(1-q.sqrt())**2*Decimal(v.numerator)/Decimal(v.denominator)/q

def check_potential():
    total=0
    for m in range(1,24):
        l=Q(m,36)
        e=1-l/(1-l/2)
        k,g,a,L,S=ordinary(e)
        require(a==l)
        rows=[coefficients(a,e),coefficients(L,Q(0))]
        require(cycle(rows,[0]*k+[1])==1-g)
        def pot(x):
            # Beyond the first minimiser at L, slopes in the index are nonnegative.
            return S*x+min((S-L)*e**i*(S-x)+i*l*g for i in range(k+1))
        for f,h in product(range(21),repeat=2):
            x=L+(S-L)*f/20
            n=a+(L-a)*h/20
            y=n+(1-n/(1-n/2))*x
            require(n*(x+n/2-1+g)+pot(y)-pot(x)>=0)
            total+=1
    print(total,'exact potential inequalities and 23 attaining cycles passed.')

def check_surrogate():
    total=0
    for q in [Q(1,10),Q(1,3),Q(3,5),Q(5,7),Q(19,20)]:
        B=1-q*q
        k,r=best(B,Q(1),Q(1))
        g=(1/q-1)**2*r
        rows=[(1,w,1-w*w,0) for w in (q,(1+q)/2,Q(1))]
        require(cycle(rows,[0]*k+[2])==1-g)
        for h in range(1,7):
            for word in product(range(3),repeat=h):
                require(1-cycle(rows,word)<=g)
                total+=1
    print(total,'exact surrogate comparisons passed.')

def root():
    def exp_range(t):
        m=28
        y=sum(t**k/factorial(k) for k in range(m+1))
        return y,y+t**(m+1)/factorial(m+1)/(1-t/(m+2))
    l,r=Q('0.9692193897724111'),Q('0.9692193897724113')
    require(exp_range(l)[1]<Q(5,3)+l and exp_range(r)[0]>Q(5,3)+r)
    require(Q('0.0421532299697413')<1/(9*(Q(5,3)+r))<1/(9*(Q(5,3)+l))<Q('0.0421532299697414'))
    print('Global ordinary supremum strictly between 4.21532299697413% and 4.21532299697414%.')

def main():
    root()
    print('ordinary failure cap, k, exact fractional saving, percent')
    for p in (1,5,10,22,50,70,90):
        e=Q(p,100)
        k,g,a,L,S=ordinary(e)
        if e<=Q(2,5):
            require(g==e*e*(1-e)/(3*(3-e)*(3-2*e)))
        print(e,k,g,f'{100*float(g):.6f}')
    rows=[coefficients(27,Q(1,10)),coefficients(29,Q(0))]
    J=cycle(rows,[0])
    A=cycle(rows,[0,1])
    require(cycle(rows,[1])==J==Q(87,2) and 1-A/J==Q(3,8120))
    print('27 and 29 check, constants, alternation and saving:',J,A,1-A/J)
    for c,R in [(Q(5,32),0),(Q(1,4),Q(3,2))]:
        require(base(coefficients(2,Q(1,2)),coefficients(3,c))[2]==R)
    check_potential()
    check_surrogate()
    print('exponential multiplier cap, k, approximate percent')
    with localcontext() as ctx:
        ctx.prec=38
        for p in (1,5,10,22,25,50,70,90,95,99):
            B=Q(p,100)
            k,g=exponential(B)
            print(B,k,f'{100*g:.8f}')
if __name__=='__main__': main()
