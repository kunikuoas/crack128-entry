"""Crack 128 Big Numbers: fast pure-Python factorer for integers < 2^62.

Strategy, cheapest first:
- Strip small prime factors with a primorial gcd trick: one gcd against
  the product of the primes up to 47, then divide out whichever hit.
- Deterministic Miller-Rabin for < 2^64 with the known 7-base set, so
  primes (the common hard case) exit in microseconds.
- Perfect powers: integer square root check, since p*p is frequent.
- Brent's variant of Pollard rho with batched gcd (batch 128) and a
  fixed polynomial ladder, so the run is deterministic.
Input: first integer N, then N integers (whitespace separated, stdin or
the harness file). Output: one line per number, prime factors ascending.
"""

import math
import sys
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n (deterministic ladder)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        y, r, q = 2, 1, 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
    return n


def split(n, out):
    """Append prime factors of n to out (unsorted)."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        split(r, out)
        split(r, out)
        return
    d = pollard_brent(n)
    split(d, out)
    split(n // d, out)


def factor_line(n):
    if n < 2:
        return str(n)
    out = []
    # One gcd finds every small factor present; divide them out singly.
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        split(n, out)
    out.sort()
    return " ".join(map(str, out))


def solve(text):
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    if len(values) < count:  # tolerate a missing count line
        values = nums
    return "\n".join(factor_line(v) for v in values) + "\n"


def main():
    import os
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as fh:
                text = fh.read().decode()
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(solve(text))


if __name__ == "__main__":
    main()
