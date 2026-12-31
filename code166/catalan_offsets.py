"""Exact iteration checks for normalized Catalan quotients, including nonzero offsets."""
from fractions import Fraction
from catalan import numbers, reduction, cycles

def check(p, d, s):
    P, m = p**d, p**s
    C = numbers(P*m)
    total = single = 0
    for c in range(P):
        f = [reduction(Fraction(C[P*k+c], C[c]*C[k]), m) for k in range(m)]
        permutes = len(set(f)) == m
        if p == 2:
            assert permutes == (c < P-1)
            if permutes:
                assert cycles(f) == ([m] if s < 3 else [m//2]*2)
        else:
            assert permutes == (2*c < P or c == P-1)
            one = permutes and cycles(f) == [m]
            predicted = (2*c < P and
                         (s == 1 or p >= 5 or d == 1 or c <= P//3-2))
            assert one == predicted, (p, d, s, c, f[:9])
            if one:
                single += 1
        total += 1
    return total, single

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    n = 0
    for p, D, S in [(2, 6, 6), (3, 4, 4), (5, 2, 3), (7, 2, 2), (11, 1, 2)]:
        total = count = 0
        for d in range(1, D+1):
            for s in range(1, S+1):
                a, b = check(p, d, s)
                total += a
                count += b
        n += total
        print(p, 'offset tests', total, 'odd-prime single cycles', count)
    print('Total offset tests', n)
