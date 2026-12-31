"""Independent finite checks. Python 3.9+, standard library. No proof uses these data."""
from math import comb
from functools import lru_cache
from fractions import Fraction
def vp(a,p):
    assert a>0
    v=0
    while a%p==0:
        a//=p;v+=1
    return v
def ppower(a,p):
    return a>1 and a==p**vp(a,p)
def digit(m,l,p,r):
    d=m+1
    u,v=(d*r+l-1)//p,(m*r+l)//p
    def h(a,t):
        b=vp(a,p)
        return sum(min(vp(i,p),b) for i in range(1,t+1))
    # Cancel the roots as rational numbers.
    num={Fraction(-j,d) for j in range(1,u+1)}|{Fraction(-j,m) for j in range(1,l+1)}
    den={Fraction(-j,d) for j in range(1,l)}|{Fraction(-j,m) for j in range(1,v+1)}
    if any(root.denominator%p for root in den-num):
        return False,False
    return True,u-v+h(d,u)-h(d,l-1)+h(m,l)-h(m,v)>=0
checks=0
for p in [3,5,7,11,13]:
    for m in range(1,81):
        d=m+1
        for l in range(1,d+1):
            ok=[digit(m,l,p,r) for r in range(p)]
            analytic=all(x for x,y in ok)
            integral=all(y for x,y in ok)
            assert analytic==((m<=2 or ppower(m,p)) if l==1 else ppower(d,p) and l>=d-2)
            assert integral==((m<=2 or m==p) if l==1 else d==p and l in (d-2,d-1))
            checks+=1
print("Raney classification, p = 3, 5, 7, 11, 13, 1 <= m <= 80:",checks,"triples")
def blocks(p,e,d,s):
    m=p**e
    P=p**(s+e-1)
    M=p**s
    @lru_cache(None)
    def a(n):return comb((m+1)*n,n)//(m*n+1)
    def quotient(n,k):
        t=Fraction(a(n),a(k))
        return (t.numerator*pow(t.denominator,-1,M))%M
    seq=[[quotient(p**d*k+c,k) for k in range(2*P)] for c in range(p**d)]
    assert all(row[:P]==row[P:] for row in seq)
    sharp=[i for i,row in enumerate(seq) if row[:P]!=row[P//p:P//p+P]]
    assert p**(d-1) in sharp
    if d==1:assert all(i in sharp for i in range(1,p))
    return len(seq)*2*P
print("p e d s period terms_checked")
for p,e,d,s in [(3,1,2,3),(3,2,2,2),(3,3,1,2),(5,1,2,2),(5,2,1,2),(7,1,1,2)]:
    print(p,e,d,s,p**(s+e-1),blocks(p,e,d,s))
