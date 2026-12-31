"""Direct minimum-period tests using exact integers and modular inverses."""
from math import comb
from fractions import Fraction
from functools import lru_cache
@lru_cache(None)
def central(k):
    return comb(2*k,k)
def block(k,p,c):
    return Fraction(central(p*k+c),central(k))
def least(p,s,c):
    m=p**s
    def reduce(x):
        return x.numerator*pow(x.denominator,-1,m)%m
    v=[reduce(block(k,p,c)) for k in range(2*m)]
    assert v[:m]==v[m:]
    r=1
    while any(v[k]!=v[k+r] for k in range(m)):
        r*=p
    return r
for p,c,d in [(3,1,6),(2,0,8)]:
    periods=[least(p,s,c) for s in range(1,d+1)]
    if p==3: assert periods==[3**k for k in range(d)]
    print('central',p,c,periods)
# C(k)=(2k+1)!/(2k)! and c=(P-1)/2.
for p in (3,5,7):
    for d in range(1,5):
        P=p**d
        for k in range(101):
            assert 2*(P*k+(P-1)//2)+1==P*(2*k+1)
print('constant block checks',3*4*101)
