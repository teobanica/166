"""Independent finite verification of two exceptional Catalan offset tests."""
import json
from math import isqrt
from pathlib import Path

data = json.loads(Path(__file__).with_name('offset_cuda.json').read_text())
upper = 5_000_000
for rec, command in zip(data["receipts"], ["quotient", "filter"], strict=True):
    assert rec['backend'] == "cuda" and not rec["fallback"]
    assert rec["command"] == command and rec["arguments"] == ["2", "0"]
    assert (rec["lo"], rec["hi"]) == (3, upper)

sieve = bytearray([1]) * (upper+1)
for p in range(2, isqrt(upper)+1):
    if sieve[p]:
        sieve[p*p::p] = bytes((upper-p*p)//p + 1)
zero, minus_three = [], []
count = total = 0
for p in range(3, upper+1, 2):
    if not sieve[p]:
        continue
    r = (pow(2, p-1, p*p)-1)//p
    count += 1
    total += r
    if r == 0:
        zero.append(p)
    if r == p-3:
        minus_three.append(p)
assert (count, total) == (data["count"], data["total"])
assert zero == data["zero"] and minus_three == data["minus_three"]
assert len(zero) == data["filter_count"]
print("Odd primes, residue sum:", count, total)
print("Zero:", zero)
print("Minus three:", minus_three)
for p in minus_three + zero:
    for d in ([1] if p in minus_three else [2, 3]):
        a = pow(2-6*p**d-12*p**(2*d), p-1, p**3)
        assert a % (p*p) == 1 and a != 1
        print("Prime, depth, second residue:", p, d, (a-1)//(p*p))
