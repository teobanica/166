"""Finite tests for the Catalan permutations. Python 3.10+, standard library."""
from fractions import Fraction


def numbers(n):
    C = [1]
    for k in range(n):
        C.append((4*k+2)*C[-1]//(k+2))
    return C


def reduction(q, m):
    return q.numerator * pow(q.denominator, -1, m) % m


def cycles(f):
    m = len(f)
    assert sorted(f) == list(range(m))
    used = set()
    sizes = []
    for start in range(m):
        if start in used:
            continue
        x = start
        length = 0
        while x not in used:
            used.add(x)
            length += 1
            x = f[x]
        assert x == start
        sizes.append(length)
    return sizes


def check(p, d, s):
    P, m = p**d, p**s
    C = numbers(2*m*P)
    for c in range(P):
        values = [reduction(Fraction(C[P*k+c], C[k]), m) for k in range(2*m)]
        assert values[:m] == values[m:]
        raw = values[:m]
        w, v = 0, C[c]
        while v % p == 0:
            w, v = w+1, v//p
        period = p**max(0, s-w)
        if p == 2 and c == P-1:
            period = 1 if s <= 2 else m//2
        assert raw == raw[period:]+raw[:period]
        if period > 1:
            t = period//p
            assert raw != raw[t:]+raw[:t]
        normalized = [reduction(Fraction(C[P*k+c], C[k]*C[c]), m) for k in range(m)]
        bijective = ((p == 2 and c < P-1) or
                     (p != 2 and (2*c < P or c == P-1)))
        assert (len(set(normalized)) == m) == bijective
        assert (len(set(raw)) == m) == (bijective and w == 0)
        if c == 0:
            assert cycles(raw) == ([m//2, m//2] if p == 2 and s >= 3 else [m])
    return P


def orbit(p, d, s):
    m = p**s
    C = numbers(p**d*m)
    f = [reduction(Fraction(C[p**d*k], C[k]), m) for k in range(m)]
    start = 0
    cycle = [start]
    while f[cycle[-1]] != start:
        cycle.append(f[cycle[-1]])
        assert len(cycle) <= m
    return cycle


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    count = tests = 0
    for p, dmax, smax in [(2, 5, 6), (3, 3, 4), (5, 2, 3), (7, 2, 2), (11, 1, 2)]:
        for d in range(1, dmax+1):
            for s in range(1, smax+1):
                count += check(p, d, s)
                tests += 1
    print(tests, "cycle decompositions and", count, "coordinate tests passed")
    print("orbit of 0 modulo 9:", orbit(3, 1, 2))
    for d in range(1, 5):
        cycle = orbit(2, d, 4)
        assert cycle[4] == 8
        print("orbit of 0 modulo 16, depth", d, cycle)
