# Arithmetic easiness IX: Raney periods and Catalan permutations

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 38 pages)](166.pdf) | [LaTeX source](166.tex) | [Code and reference files](code166/)

## A single cycle modulo 9

Divide before reducing. For the Catalan numbers, iteration of $k\to C_{3k}/C_k$ modulo $9$ gives the cycle $0\to1\to5\to6\to7\to2\to3\to4\to8\to0$. The Catalan sequence itself has no periodic tail modulo any prime.

We classify Catalan quotient permutations modulo prime powers and determine their cycle counts. For Raney numbers we characterize p-integral digit quotients and compute joint block periods.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code166
python3 -B check.py
```

The [runner](code166/check.py) compares the output of 10 programs with their reference files, ignoring whitespace. See the [expected output](code166/checks.txt), the [program notes](code166/README.md) and [Section 12](166.pdf#page=36) for the scope of the calculations. The Python checks use the archived sieve records. The GPU calculation is optional.
