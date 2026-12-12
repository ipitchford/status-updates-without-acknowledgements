"""Reference solver. Parameters (duration, failure probability).
Use a stable action as 0. Supply integer or Fraction coefficients for exact
comparisons. The default exponential conversion is floating point.
For the exponential objective divide returned costs by alpha.
"""
from fractions import Fraction as Q
from math import expm1, inf

def coefficients(n,e,alpha=0,em1=expm1):
    if alpha==0: return (Q(n),Q(n),e,n*n*Q(1,2))
    a=em1(alpha*n)
    return (n,a,e*(1+a),a)

def base(i,j):
    n,a,b,d=i
    m,c,t,f=j
    if isinstance(a,int): a=Q(a)
    if b>=1: raise ValueError("choose a stable anchor")
    z=a/(1-b)
    J=(d+a*z)/n
    g=c-(1-t)*z
    R=f+2*c*z-(1-t)*z*z-J*m
    return J,g,R

def cycle(params,w):
    """Exact forward recurrence in periodic equilibrium."""
    u,v=0,1
    for i in w:
        n,a,b,d=params[i]
        u,v=a+b*u,b*v
    if v>=1: return inf
    x=Q(u,1)/(1-v) if isinstance(u,int) else u/(1-v)
    cost=total=0
    for i in w:
        n,a,b,d=params[i]
        cost+=a*x+d
        total+=n
        x=a+b*x
    return cost/total

def word(l,m):
    """l zeros and m ones."""
    return [((i+1)*m)//(l+m)-(i*m)//(l+m) for i in range(l+m)]

def at(i,j,l,m):
    """Return J and one-sided slope numerators wrt r=zeros/ones, sign test L<=0<=R.
    At r=0 ignore the left derivative. Infinite J if not stable.
    """
    n,_,b,_=i
    t,_,c,_=j
    J,g,R=base(i,j)
    P=b**l*c**m
    # Keep both derivative divisions exact when b and c are integers.
    if isinstance(P,int): P=Q(P)
    if P>=1: return inf,-inf,-inf
    h=1-P
    S=Dl=Dr=0
    for k in range(1,m+1):
        q,w=divmod(k*l,m)
        v=c**(k-1)
        S+=v*b**q*(1+(b-1)*Q(w,m))/h
        u=v*(b-1)*(k/h+m*P/(h*h))
        Dr+=u*b**q
        Dl+=u*b**(q-int(w==0 and q>=1))
    t=t+n*Q(l,m)
    A=R+g*g*S
    return J+A/t,t*g*g*Dl-n*A,t*g*g*Dr-n*A

def search(i,j,limit=200):
    """Return candidate, upper cost, status. Only use exact inputs to certify.
    If denominator cap is exceeded return one feasible upper bound.
    """
    J,g,R=base(i,j)
    if R>=0: return (1,0),J,'anchor'
    if j[2]<1 and base(j,i)[2]>=0: return (0,1),base(j,i)[0],'other'
    a,b,c,d=0,1,1,0
    best=((1,0),J,'upper only')
    while limit is None or a+b+c+d<=limit:
        l,m=a+c,b+d
        y,L,U=at(i,j,l,m)
        if y<best[1]: best=((l,m),y,'upper only')
        if L<=0<=U: return (l,m),y,'slope test'
        if U<0: a,b=l,m
        else: c,d=l,m
    return best
