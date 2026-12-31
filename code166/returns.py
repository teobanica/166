"""Finite certificate for exceptional Catalan cycles and independent small tests."""
from functools import lru_cache
from math import factorial
from fractions import Fraction
from collections import Counter
from catalan import numbers, reduction, cycles


def coordinate(p, s):
    modulus = p**s
    product = [1]
    for k in range(1, modulus+1):
        product.append(product[-1] * (k if k % p else 1) % modulus)

    @lru_cache(None)
    def fact(n):
        if n == 0:
            return (1, 0)
        a, b = fact(n//p)
        q, r = divmod(n, modulus)
        return product[r] * a * pow(product[-1], q, modulus) % modulus, b+n//p

    @lru_cache(None)
    def cat(n):
        u, v = fact(2*n)
        a, b = fact(n)
        c, e = fact(n+1)
        return u * pow(a*c, -1, modulus) % modulus, v-b-e

    def f(P, c, k):
        u, v = cat(P*k+c)
        a, b = cat(k)
        j, r = cat(c)
        assert v-b-r >= 0
        return u * pow(a*j, -1, modulus) * pow(p, v-b-r, modulus) % modulus
    return f


def kind(d, c):
    if d == 2 or c+1 < 4*3**(d-2):
        return 2
    if d == 3 or c+1 < 13*3**(d-3):
        return 3
    return 4


def certificate():
    f = coordinate(3, 6)
    for d in range(2, 7):
        P = 3**d
        counts = Counter()
        for c in range(P//3-1, P//2+1):
            def g(x):
                return f(P, c, x)
            differences = [(g(g(g(3*i)))-3*i) % 729 for i in range(5)]
            coeff = []
            for j in range(5):
                q = 3 if j >= 3 else 1
                assert differences[0] % q == 0
                coeff.append(differences[0]//q * pow(factorial(j)//q, -1, 243) % 243)
                differences = [(b-a) % 729 for a, b in zip(differences, differences[1:])]
            e = kind(d, c)
            assert all(x % 3**e == 0 for x in coeff)
            red = tuple(x//3**e % 3 for x in coeff)
            assert red[2:] == (0, 0, 0)
            if e < 4:
                assert red[0] and not red[1]
            else:
                assert red[1] == 1
            counts[e] += 1
        print("depth", d, "counts of types 2, 3, 4:", *(counts[e] for e in (2, 3, 4)))


def expected(d, c, s):
    e = kind(d, c)
    if e < 4:
        length = 3**(1+max(0, s-e))
        return Counter({length: 3**s//length})
    counts = Counter({3: 1})
    for h in range(s-1):
        length = 3**(1+max(0, s-4-h))
        points = 2*3**(s-1-h)
        assert points % length == 0
        counts[length] += points//length
    return counts


def small():
    checks = 0
    for d, s in [(2, 6), (3, 6), (4, 6), (5, 5), (6, 5)]:
        f = coordinate(3, s)
        P = 3**d
        for c in range(P//3-1, P//2+1):
            values = [f(P, c, x) for x in range(3**s)]
            assert Counter(cycles(values)) == expected(d, c, s)
            checks += 1
    print("Exceptional cycle multisets checked:", checks)
    checks = 0
    values = 0
    for p, d, s in [(3, 1, 5), (3, 2, 5), (5, 1, 4), (5, 2, 3), (7, 1, 3),
                    (7, 2, 2), (11, 1, 2), (13, 1, 2), (17, 1, 2)]:
        P, mod = p**d, p**s
        m = next(i for i in range(1, p) if pow(2, i, p) == 1)
        q = ((2**m-1)//p - (3*m if d == 1 else 0)) % p
        C = numbers(P*mod)
        data = [reduction(Fraction(C[P*x+P-1], C[P-1]*C[x]), mod) for x in range(mod)]
        f = coordinate(p, s)
        assert data == [f(P, P-1, x) for x in range(mod)]
        values += mod
        if q:
            pred = Counter({1: 1})
            for j in range(s):
                pred[m*p**j] += (p-1)//m
            assert Counter(cycles(data)) == pred
            checks += 1
    print("Last-coordinate shell laws checked:", checks)
    print("Independent exact Catalan comparisons:", values)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    certificate()
    small()
