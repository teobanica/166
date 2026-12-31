"""Compare polynomial ball counts, shell laws and complete permutation orbits."""
from collections import Counter
from math import comb, factorial
from returns import coordinate


def valuation(x, p):
    assert x
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def coefficients(values, p, s):
    # Pointwise interpolation suffices. For restricted integral series
    # Delta^j is a multiple of j!, hence turns zero modulo p^s.
    n = 1
    mod = p**s
    while factorial(n) % mod:
        n += 1
    differences = values[:n]
    assert len(differences) == n
    a = [0]*n
    basis = [1]
    for j in range(n):
        factor = factorial(j)
        loss = p**valuation(factor, p)
        assert differences[0] % loss == 0
        c = differences[0]//loss * pow(factor//loss, -1, mod//loss) % (mod//loss)
        for i, u in enumerate(basis):
            a[i] = (a[i]+u*c) % mod
        differences = [(v-u) % mod for u, v in zip(differences, differences[1:])]
        basis = [(-j*u+v) % mod for u, v in zip(basis+[0], [0]+basis)]
    return a


def evaluate(a, x, mod):
    v = 0
    for t in reversed(a):
        v = (v*x+t) % mod
    return v


def roots(a, p, s, units=False):
    # Count admissible residue classes modulo p^s by ball recursion.
    if s == 0:
        assert not units
        return 1
    a = [t % (p**s) for t in a]
    if not any(a):
        return p**s - int(units)*p**(s-1)
    z = min(valuation(t, p) for t in a if t)
    if z:
        return p**z * roots([t//(p**z) for t in a], p, s-z, units)
    count = 0
    for r in range(int(units), p):
        if evaluate(a, r, p):
            continue
        child = [p**j*sum(comb(k, j)*a[k]*r**(k-j) for k in range(j, len(a)))
                 for j in range(len(a))]
        assert all(t % p == 0 for t in child)
        count += roots([t//p for t in child], p, s-1)
    return count


def test(f, p, s, wanted=None):
    mod = p**s
    m = next(j for j in range(1, p) if pow(2, j, p) == 1)
    data = [f(j) % mod for j in range(mod)]
    alpha, = (j for j, x in enumerate(data) if j == x)
    seen = set()
    observed = Counter()
    for i in range(mod):
        if i in seen:
            continue
        j, length = i, 0
        while j not in seen:
            seen.add(j)
            j = data[j]
            length += 1
        assert j == i
        if i != alpha:
            observed[valuation(i-alpha, p), length] += 1
    vals = []
    for y in range(mod):
        k = (y+alpha) % mod
        for _ in range(m):
            k = data[k]
        vals.append((k-alpha-y) % mod)
    a = coefficients(vals, p, s)
    for y in range(mod):
        assert evaluate(a, y, mod) == vals[y]
    predicted = Counter()
    for h in range(s):
        b = [t*p**(h*j) for j, t in enumerate(a)]
        N = {r: roots(b, p, r, True)//p**h for r in range(h+1, s+1)}
        for j in range(s-h):
            t = N[s-j] if j == 0 else N[s-j]-N[s-j+1]//p
            assert t % m == 0 and t >= 0
            predicted[h, m*p**j] += t//m
        if wanted is not None:
            size = (p-1)*p**(s-1-h)
            length = m*p**max(0, s-h-wanted)
            assert observed[h, length]*length == size
    assert predicted == observed
    return len(observed)


def main():
    direct = 0
    for p, d, s in [(3, 1, 5), (3, 4, 6), (5, 1, 4), (7, 2, 3), (47, 1, 3)]:
        P = p**d
        value = coordinate(p, s)
        count = test(lambda x: value(P, P-1, x), p, s, 2 if p == 47 else 1)
        direct += p**s
        print("Prime, depth, precision, shell-length pairs:", p, d, s, count)
    print("Catalan residues checked:", direct)
    # Force nonconstant valuations, repeated roots and a zero displacement
    # by perturbing a finite order map. No exceptional-prime claim here.
    n = 0
    for p, s in [(3, 7), (5, 5), (7, 4)]:
        w = pow(2, p**s, p**s)
        m = next(i for i in range(1, p) if pow(2, i, p) == 1)
        for k in range(4):
            test(lambda x: w*x*(1+p*p*(x**m-1)**k), p, s)
            n += 1
        test(lambda x: w*x, p, s)
        n += 1
    print("Auxiliary isometries checked:", n)


if __name__ == '__main__':
    main()
