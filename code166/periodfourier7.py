"""Exact small checks for cancellation of weighted factorial blocks."""
from math import comb
from fractions import Fraction as Q
def kernel(n,p):
    return Q(comb(2*p*n,p*n),comb(2*n,n))
def runblocks(p):
    for s in (1,2):
        h=p**s
        D=[kernel(n,p) for n in range(2*h)]
        assert all(v.denominator%p for v in D)
        samples=[(1+n)*d+(-(1+n)*d+n) for n,d in enumerate(D)]
        assert all(x==n for n,x in enumerate(samples))
        first=next(i for i in range(1,h+1) if all((x-samples[n+i])%h==0 for n,x in enumerate(samples[:h])))
        assert first==h
        print("kernel cancellation",p,s,first)

if __name__ == "__main__":
    for p in (2,3,5):
        runblocks(p)
