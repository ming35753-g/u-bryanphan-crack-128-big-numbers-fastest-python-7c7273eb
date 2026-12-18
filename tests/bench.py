"""Correctness checks and benchmarks for main.py.

Run:  python3 tests/bench.py [kit-examples-dir]

Checks, in order:
  1. the public examples (if the kit path is given), byte-compared;
  2. differential test against brute-force trial division for n < 200000
     (sampled) plus every n < 5000;
  3. generated cases with known factorisations: primes near 2**62,
     prime powers, products of two primes near 2**31, evens, small
     values, 2**62 - 1, Carmichael numbers and strong pseudoprimes,
     repeated values;
  4. timing on simulated hidden-like batches of 128 numbers (about 5
     hard semiprimes with both factors above 2**28, about 11 more with
     a factor above 2**24, the rest a mix of primes, small-times-large,
     smooth numbers and prime powers), plus per-example subprocess
     wall times including interpreter start.
"""

import importlib.util
import os
import random
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
spec = importlib.util.spec_from_file_location("main", os.path.join(ROOT, "main.py"))
main = importlib.util.module_from_spec(spec)
spec.loader.exec_module(main)

rng = random.Random(20261218)


def brute(n):
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def is_prime_ref(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prime_in(lo, hi):
    while True:
        cand = rng.randrange(lo | 1, hi, 2)
        if is_prime_ref(cand):
            return cand


def check_examples(kit):
    ok = True
    for name in sorted(os.listdir(os.path.join(kit, "input"))):
        stem = name[:-3]
        with open(os.path.join(kit, "input", name), "rb") as fh:
            data = fh.read()
        with open(os.path.join(kit, "reference", stem + ".out"), "rb") as fh:
            want = fh.read()
        got = main.solve(data)
        status = "OK " if got == want else "FAIL"
        ok &= got == want
        # subprocess wall time, interpreter start included, env-dir mode
        times = []
        for _ in range(5):
            with tempfile.TemporaryDirectory() as td:
                in_dir = os.path.join(td, "in")
                out_dir = os.path.join(td, "out")
                os.makedirs(in_dir)
                with open(os.path.join(in_dir, name), "wb") as fh:
                    fh.write(data)
                env = dict(os.environ, MAKEFUN_INPUT_DIR=in_dir,
                           MAKEFUN_OUTPUT_DIR=out_dir)
                t0 = time.perf_counter()
                subprocess.run([sys.executable, "-P", "-s",
                                os.path.join(ROOT, "main.py")],
                               env=env, check=True, capture_output=True)
                times.append(time.perf_counter() - t0)
        print(f"example {stem}: {status} subprocess wall "
              f"min={min(times)*1e3:.1f}ms median={sorted(times)[2]*1e3:.1f}ms")
    return ok


def check_differential():
    for n in range(2, 5000):
        assert main.factor(n) == brute(n), n
    for _ in range(3000):
        n = rng.randrange(2, 200000)
        assert main.factor(n) == brute(n), n
    print("differential vs brute force: OK")


def check_generated():
    cases = []  # (n, expected sorted factors)
    big_prime = 4611686018427387847  # 2**62 - 57
    cases.append((big_prime, [big_prime]))
    cases.append((2305843009213693951, [2305843009213693951]))  # 2**61 - 1
    cases.append(((1 << 62) - 1, [3, 715827883, 2147483647]))
    cases.append(((1 << 62) - 2, [2, 2305843009213693951]))
    cases.append((1 << 61, [2] * 61))
    cases.append((3 ** 39, [3] * 39))
    p = 999999937
    cases.append((p * p, [p, p]))
    q = prime_in(1 << 30, 1 << 31)
    cases.append((q ** 2, [q, q]))                    # square above 2**28
    r = prime_in(1 << 20, 1 << 21)
    cases.append((r ** 3, [r, r, r]))                 # prime cube
    cases.append((2 * big_prime // 2 if False else 2 * 2305843009213693951,
                  [2, 2305843009213693951]))
    for carmichael, facs in [(561, [3, 11, 17]), (1105, [5, 13, 17]),
                             (1729, [7, 13, 19]), (41041, [7, 11, 13, 41]),
                             (2047, [23, 89]),
                             (3215031751, [151, 751, 28351]),
                             (3825123056546413051, None)]:
        cases.append((carmichael, facs or brute(carmichael)
                      if carmichael < 10 ** 7 else None))
    # strong pseudoprime to the first 11 prime bases; factor it by
    # construction check instead: product of the returned factors.
    spsp = 3825123056546413051
    cases[-1] = (spsp, None)
    for _ in range(30):  # products of two primes near 2**31
        a, b = prime_in(1 << 30, 1 << 31), prime_in(1 << 30, 1 << 31)
        cases.append((a * b, sorted([a, b])))
    for _ in range(20):  # small prime times large prime
        a, b = prime_in(1000, 10 ** 9), prime_in(1 << 40, 1 << 52)
        if a * b < (1 << 62):
            cases.append((a * b, sorted([a, b])))
    for _ in range(20):  # p**2 * q
        a, b = prime_in(1 << 15, 1 << 20), prime_in(1 << 20, 1 << 22)
        cases.append((a * a * b, sorted([a, a, b])))
    cases.append((2, [2]))
    cases.append((3, [3]))
    cases.append((4, [2, 2]))
    for n, want in cases:
        got = main.factor(n)
        prod = 1
        for f in got:
            prod *= f
            assert is_prime_ref(f), (n, f)
        assert prod == n, (n, got)
        assert got == sorted(got), (n, got)
        if want is not None:
            assert got == want, (n, got, want)
    # repeated values through solve()
    data = b"5\n360\n360\n999999937\n360\n2\n"
    assert main.solve(data) == b"2 2 2 3 3 5\n2 2 2 3 3 5\n999999937\n" \
                               b"2 2 2 3 3 5\n2\n"
    print(f"generated cases: OK ({len(cases)} cases)")


def hidden_like_batch(seed):
    """128 numbers shaped like the hardest hidden tests in the rules."""
    r = random.Random(seed)
    saved = rng
    globals()["rng"] = r
    try:
        nums = []
        for _ in range(5):      # both factors above 2**28 (hardest; cap ~5)
            nums.append(prime_in(1 << 29, 1 << 31) * prime_in(1 << 29, 1 << 31))
        for _ in range(6):      # both above 2**24 (cap ~11 incl. the 5)
            nums.append(prime_in(1 << 24, 1 << 28) * prime_in(1 << 30, 1 << 34))
        for _ in range(30):     # primes of every size
            bits = r.randrange(10, 62)
            nums.append(prime_in(1 << (bits - 1), 1 << bits))
        for _ in range(30):     # small prime (<= 2**24) times larger prime
            a = prime_in(1000, 1 << 24)
            nums.append(a * prime_in(1 << 20, (1 << 62) // a))
        for _ in range(20):     # three/four mid primes
            n = 1
            for _ in range(r.choice((3, 4))):
                n *= prime_in(1 << 12, 1 << 20)
            nums.append(n if n < (1 << 62) else prime_in(1 << 40, 1 << 41))
        for _ in range(16):     # smooth / repeated small factors
            n = 1
            while n < (1 << 55):
                n *= r.choice((2, 3, 5, 7, 11, 13))
            nums.append(n)
        for _ in range(8):      # prime powers
            p = prime_in(1000, 1 << 21)
            nums.append(p * p if r.random() < 0.5 else p ** 3 % (1 << 62) | 1)
        for _ in range(8):      # uniform-ish composites
            nums.append(prime_in(1 << 10, 1 << 16) * prime_in(1 << 40, 1 << 46))
        r.shuffle(nums)
        return nums[:128]
    finally:
        globals()["rng"] = saved


def bench_batches():
    worst = 0.0
    for seed in range(6):
        nums = hidden_like_batch(1000 + seed)
        data = (str(len(nums)) + "\n" + "\n".join(map(str, nums)) + "\n").encode()
        main.solve(data)  # warm
        times = []
        for _ in range(5):
            t0 = time.perf_counter()
            out = main.solve(data)
            times.append(time.perf_counter() - t0)
        # verify product of factors per line
        for x, line in zip(nums, out.decode().splitlines()):
            prod = 1
            for tok in line.split():
                prod *= int(tok)
            assert prod == x
        med = sorted(times)[2]
        worst = max(worst, med)
        print(f"batch seed={1000+seed}: median solve {med*1e3:.1f}ms "
              f"min {min(times)*1e3:.1f}ms")
    print(f"worst hidden-like batch median: {worst*1e3:.1f}ms "
          f"(cap 750ms incl. interpreter start)")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        assert check_examples(sys.argv[1])
    check_differential()
    check_generated()
    bench_batches()
    print("ALL OK")
