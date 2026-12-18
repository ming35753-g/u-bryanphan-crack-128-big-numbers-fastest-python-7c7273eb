# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ming35753-g/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ming35753-g/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers, each between 2 and 2^62 - 1, as fast as
possible in Python. Each output line holds the prime factors in
non-decreasing order with multiplicity, space-separated.

## How it runs

`main.py` (Python 3.13, standard library only) reads the single
`*.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `*.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`). With no
input file present it falls back to stdin/stdout for local checks:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## Algorithm

1. **Small factors by one gcd.** `gcd(n, product of primes < 1000)` is
   1 exactly when `n` has no prime factor below 1000; otherwise it
   holds each such prime once, identifying them by trial-dividing the
   (usually tiny) gcd instead of `n`. The gcd runs in C and beats 168
   Python-level trial divisions in the common no-small-factor case.
2. **Perfect powers.** Square check via `math.isqrt`, cube check via
   float cube root with neighbour verification, before any search.
3. **Primality.** Deterministic Miller-Rabin for `n < 2^64` with the
   seven-base set (2, 325, 9375, 28178, 450775, 9780504,
   1795265022), so strong pseudoprimes to small-base sets and
   Carmichael numbers are judged correctly.
4. **Pollard-Brent rho** with a gcd every 128 steps, the difference
   product reduced mod `n` only every four steps (three of four
   modular reductions saved), both inner loops unrolled four-wide,
   and a deterministic polynomial/start derived from `n` so repeated
   runs write identical bytes.
5. **Pollard p-1 pause.** If rho spends ~4096 evaluations without a
   factor, it pauses once for a p-1 stage (B = 2000): a single
   built-in `pow` in C with exponent `lcm(1..2000)` finds a factor
   `p` whenever `p - 1` is 2000-smooth. Measured on random
   semiprimes this is ~11% faster on hard (both factors above 2^29)
   and ~17% faster on medium (smaller factor 2^24..2^28) cases than
   rho alone; on failure rho resumes with its state intact.

Repeated inputs are answered from a cache.

## Tests

```sh
python3 tests/bench.py <kit>/examples
```

checks the public examples byte-for-byte (including subprocess wall
time), differential-tests against brute force, verifies generated
cases with known factorisations (primes near 2^62, prime powers,
products of two primes near 2^31, 2^62 - 1, Carmichael numbers,
strong pseudoprimes, repeated values), and times simulated
hidden-like batches of 128 numbers.

## License

MIT
