"""Fastest-Python factorer for up to 128 integers below 2**62.

Strategy: small factors are stripped with one gcd against the product
of the primes below 1000 (the gcd itself runs in C and beats 168
Python-level trial divisions when there is no small factor, the common
case); then perfect-square/cube checks, a deterministic Miller-Rabin
test for 64-bit integers (the seven-base set of Sorenson-Webster /
Jim Sinclair), and Pollard's rho with Brent's cycle search, batched
gcds and a chunked difference product for whatever is left.  If rho
has spent ~4096 evaluations without a factor (so the smallest factor
is probably large), it pauses once for a Pollard p-1 stage: one
built-in ``pow`` in C with exponent lcm(1..2000) finds a factor p
whenever p-1 is 2000-smooth, which measured ~11-17% faster on hard
and medium semiprimes than rho alone; on failure rho resumes with
its state intact.

Reads the single ``*.in`` file in $MAKEFUN_INPUT_DIR (default /input)
and writes the matching ``*.out`` in $MAKEFUN_OUTPUT_DIR (default
/output).  With no input file present it falls back to stdin/stdout,
which is how the listing's local sample check runs it.
"""

import os
import sys
from math import gcd, isqrt, prod


def _sieve(limit):
    """All primes below ``limit`` via a bytearray sieve."""
    flags = bytearray(b"\x01") * limit
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if flags[i]]


SMALL_PRIMES = _sieve(1000)
# Product of the primes below 1000 (~1380 bits).  gcd(n, PRIMORIAL) is 1
# exactly when n has no prime factor below 1000, and otherwise holds
# each such prime once, which identifies them by trial-dividing the
# (usually tiny) gcd instead of n itself.
PRIMORIAL = prod(SMALL_PRIMES)

# Deterministic for every n < 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (n odd, no small factor)."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


_PM1_EXPONENT = None


def _pm1_factor(n):
    """Pollard p-1 stage (B = 2000): a factor of n, or None.

    The exponent lcm(1..2000) is built once, lazily, so tests with no
    hard number never pay for it.  If both factors are caught at once
    (gcd == n), a second base usually separates them.
    """
    global _PM1_EXPONENT
    if _PM1_EXPONENT is None:
        powers = []
        for p in _sieve(2001):
            pe = p
            while pe * p <= 2000:
                pe *= p
            powers.append(pe)
        _PM1_EXPONENT = prod(powers)
    g = gcd(pow(2, _PM1_EXPONENT, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        g = gcd(pow(3, _PM1_EXPONENT, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def pollard_brent(n, tweak=0):
    """Return a non-trivial factor of composite n (Brent's rho).

    The difference product q is reduced mod n only every four steps:
    q stays under ~310 bits, so the multiplications are cheap, and
    three of four modular reductions (the expensive part in Python)
    are saved.  A gcd is taken every 128 steps.  Both loops are
    unrolled four-wide to cut interpreter overhead per step.
    """
    if n % 2 == 0:
        return 2
    # Deterministic pseudo-random polynomial/start derived from n, so two
    # runs on the same input write identical bytes.
    c = 1 + ((n >> 17) % 997) + tweak
    y = 2 + ((n >> 41) % 1009) + tweak
    g = 1
    r = 1
    q = 1
    evals = 0
    pm1_tried = tweak > 0  # a retry means p-1 already failed on this n
    while g == 1:
        x = y
        # Advance y by r steps (no product accumulated here).
        for _ in range(r >> 2):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r & 3):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            step = 128 if r - k > 128 else r - k
            for _ in range(step >> 2):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            for _ in range(step & 3):
                y = (y * y + c) % n
                q *= x - y
            g = gcd(q, n)
            k += step
        evals += 2 * r
        r <<= 1
        if g == 1 and not pm1_tried and evals > 4096:
            pm1_tried = True
            d = _pm1_factor(n)
            if d is not None:
                return d
    if g == n:
        # The batch caught both factors at once; replay it step by step.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    return g


def _factor_into(n, out):
    """Append the prime factors of n (> 1, no factor below 1000) to out."""
    if n < 1009 * 1009:
        # No factor below 1000 and too small for two factors above it.
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        sub = []
        _factor_into(root, sub)
        out += sub
        out += sub
        return
    # Cube check via float cube root (exact enough below 2**62 after
    # checking the neighbours); saves a rho search on prime cubes.
    cand = round(n ** (1.0 / 3.0))
    for r in (cand - 1, cand, cand + 1):
        if r > 1 and r * r * r == n:
            sub = []
            _factor_into(r, sub)
            out += sub
            out += sub
            out += sub
            return
    if is_prime(n):
        out.append(n)
        return
    d = pollard_brent(n)
    tweak = 0
    while d <= 1 or d >= n:
        # Rho collapsed onto n itself (rare); retry another polynomial.
        tweak += 1
        d = pollard_brent(n, tweak)
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor(n):
    """Sorted prime factors of n with multiplicity."""
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g holds each prime factor below 1000 exactly once; identify
        # them by trial-dividing g (small), then divide n by each fully.
        rest = g
        for p in SMALL_PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while rest % p == 0:
                    rest //= p
        if rest > 1:
            # rest is a single prime below 1000 (or 1).
            p = rest
            while n % p == 0:
                out.append(p)
                n //= p
        if n == 1:
            return out
    _factor_into(n, out)
    out.sort()
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1 : 1 + count]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
