"""Outward rational enclosures for the two exponential benchmarks in W&J."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
from fractions import Fraction as Q
from math import factorial
from binary import base,cycle,at
from itertools import product
class I:
    def __init__(self,l,h=None):
        self.l=Q(l)
        self.h=self.l if h is None else Q(h)
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,x):
        x=box(x)
        return I(self.l+x.l, self.h+x.h)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return x+(-self)
    def __mul__(self,x):
        x=box(x)
        z=[a*b for a,b in product((self.l,self.h),(x.l,x.h))]
        return I(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=box(x)
        if x.l<=0<=x.h:raise ValueError('interval contains zero')
        return self*I(1/x.h,1/x.l)
    def __rtruediv__(self,x):return box(x)/self
    def __pow__(self,n):
        if n<0:return 1/(self**(-n))
        z=I(1)
        for _ in range(n):z*=self
        return z
    def __ge__(self,x):
        if self.l>=box(x).h:return True
        if self.h<box(x).l:return False
        raise ValueError('overlap')
    def __repr__(self):
        d=10**10
        from decimal import Decimal
        return f'[{Decimal(int(self.l*d//1))/d}, {Decimal(int(-((-self.h*d)//1)))/d}]'
def box(x): return x if isinstance(x,I) else I(x)
def mode(n,e,alpha):
    x=alpha*n
    m=32
    if not 0<x<m+2:raise ValueError()
    s=sum(x**k/factorial(k) for k in range(m+1))
    y=I(s,s+x**(m+1)/factorial(m+1)/(1-x/(m+2)))
    return (n,y-1,y*Q(e),y-1)

def main():
    alpha=Q('.02')
    i=mode(50,'.35',alpha)
    j=mode(121,'.02',alpha)
    C,L,U=at(i,j,7,1)
    if not (L.h<0<U.l): raise ArithmeticError()
    print('W&J two-code benchmark: 7:1 exact sign test',L,U)
    B=base(j,i)[0]
    print('Period, short, long, improvement (%)',C/alpha,base(i,j)[0]/alpha,B/alpha,100*(1-C/B))
    alpha=Q('.005')
    menu=[mode(n,e,alpha) for n,e in zip(range(325,426,25),['.22','.07','.016','.004','.001'])]
    if not menu[0][2].l>1:raise ArithmeticError()
    for k,v in enumerate(menu):
        if k==2:continue
        J,g,R=base(menu[2],v)
        if min(g.l,R.l)<=0:raise ArithmeticError()
        print('Five-code',v[0],'g and R',g,R)
    print('375 penalty',J/alpha)
if __name__=='__main__':main()
