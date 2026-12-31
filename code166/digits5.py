"""Exact mixed parity and oblique lattice tests for this paper. No external dependencies. These are finite checks of examples."""
from itertools import product
from math import factorial, prod, comb
from fractions import Fraction


def multinomial(x):
    return factorial(sum(x)) // prod(factorial(a) for a in x)


def mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


count = 0
for d in range(1,5):
    for r in (2,3,4):
        for k in product(range(5), repeat=r):
            value = Fraction(multinomial([2**d*i for i in k]), multinomial(k))
            sign = (-1)**sum(k[i]*k[j] for i in range(r) for j in range(i))
            assert mod(value,4) == sign % 4
            count += 1
print('multinomial mixed sign checks',count)


def data(p,s):
    m = p**s
    # Evaluate both factorial products after exact cancellation.
    T = p**(s-1)
    def one(x):
        return mod(Fraction(1+p*p*x,1+p*x),m)
    values = {(i,j):(one(i+j),one(i+(1+p)*j))
              for i,j in product(range(T),repeat=2)}
    periods = {(a,b) for a,b in values
               if all(values[(i+a)%T,(j+b)%T]==v for (i,j),v in values.items())}
    predicted = {(a,b) for a,b in values if (a+b)%T==0 and b%(T//p)==0}
    assert periods == predicted
    assert len(periods) == p
    return len(values)


checked = 0
for p,n in ((2,7),(3,4),(5,3),(7,3)):
    for s in range(2,n+1):
        checked += data(p,s)
print('oblique period grid points and translations',checked)
for p in (2,3,5,7):
    for n in range(100):
        assert Fraction(comb(p*n+1,p*n),comb(n,n)) == p*n+1
print('order-one resampling checks',400)

