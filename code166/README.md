# Arithmetic easiness IX: Raney periods and Catalan permutations

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected output and Section 12 of `166.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `digit2_check.py` | `digit2_check.txt` |
| `digits5.py` | `digits5.txt` |
| `fuss_check.py` | `fuss_check.txt` |
| `period3.py` | `period3.txt` |
| `periodfourier7.py` | `periodfourier7.txt` |
| `catalan.py` | `catalan.txt` |
| `catalan_offsets.py` | `catalan_offsets.txt` |
| `returns.py` | `returns.txt` |
| `shells.py` | `shells.txt` |
| `offset_sieve.py` | `offset_sieve.txt` |

`digit2_check.py` also computes the 343 ratios for p = D = 7, l = 4, 0 <= k < 49 and 0 <= r < 7 from binomial coefficients. The only negative valuation is -1 at k = 40, r = 6.

`periodfourier7.py` contains only the factorial part of the shared program.

The program shells.py checks the recursive counts by complete finite orbits, including the exceptional prime 47 and 15 auxiliary isometries. The program offset_sieve.py checks the prime sweep and multiplier congruences using the archived offset_cuda.json. Reproduction with the 9 paper runners uses the CPU only.

The finite certificate in returns.py is part of the proof for exceptional offsets at 3. It covers all 189 required cases after the depth reduction. The additional cycle tests are independent of that reduction and include comparisons with exact Catalan numbers.

## Optional CUDA replay

In PrimeLabCUDA2 2.0.0 run prime.cmd quotient 3 5000000 2 0 and prime.cmd filter 3 5000000 2 0. For each quotient row (p,r) retain p when r=0 or r=p-3. Count all rows and add the ordinary residues without modular reduction. The filter separately counts the first condition. The JSON records contain the observed GPU timings and the summary, without the individual rows. The internal CUDA path reported fallback false and verified false. The standard-library CPU program independently recomputes every aggregate from scratch and checks the multiplier residues modulo p cubed.
