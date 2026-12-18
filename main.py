#!/usr/bin/env python3
"""Sum of all positive divisors for up to 128 integers below 2^62.

Strategy: trial division by the primes below 1000, a deterministic
Miller-Rabin test for 64-bit integers, and Pollard's rho with Brent's
cycle search (batched gcd) for the remaining composite factors.
The divisor sum is then built from the prime factorisation as the
product over p^e || n of (p^(e+1) - 1) / (p - 1).
"""

import os
import sys
from math import gcd


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _small_primes()

# Deterministic Miller-Rabin bases for every integer below 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _BASES:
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


def _pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic starts derived from n keep runs reproducible;
    # each retry moves to the next polynomial constant.
    seed = n % 1000003
    attempt = 0
    while True:
        attempt += 1
        y = (seed + attempt * 97) % n
        c = (attempt * 2654435761 + 1) % n
        if c == 0 or c == n - 2:
            c = 1
        m = 128
        g = 1
        r = 1
        q = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = m if m < r - k else r - k
                for _ in range(take):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = (q * diff) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # The batch overshot: walk the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = gcd(diff, n)
        if g != n:
            return g
        # This polynomial failed; retry with the next constant.


def _factor_into(n, counts):
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        d = _pollard_brent(m)
        stack.append(d)
        stack.append(m // d)


def divisor_sum(n):
    """Return sigma(n), the sum of all positive divisors of n >= 1.

    Small prime factors are stripped by trial division first, so the
    Miller-Rabin / Pollard-rho path only sees the hard remainder.
    """
    if n == 1:
        return 1
    counts = {}
    m = n
    for p in _SMALL:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            counts[p] = e
            if m == 1:
                break
    if m > 1:
        _factor_into(m, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve(values):
    cache = {}
    out = []
    for v in values:
        r = cache.get(v)
        if r is None:
            r = divisor_sum(v)
            cache[v] = r
        out.append(str(r))
    return "\n".join(out) + ("\n" if out else "")


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_path = None
    try:
        names = sorted(os.listdir(input_dir))
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = os.path.join(input_dir, name)
            break
    if in_path is not None:
        with open(in_path, "r", encoding="utf-8") as fh:
            data = fh.read()
    else:
        # Local testing fallback: read stdin, write stdout.
        data = sys.stdin.read()
    nums = [int(tok) for tok in data.split()]
    if not nums:
        return
    # First token is the declared count. Clamp a negative count to zero
    # and, if the file holds fewer values than declared, process the
    # values that are actually present instead of failing; any extra
    # trailing tokens beyond the declared count are ignored.
    count = max(0, nums[0])
    values = nums[1:1 + count]
    text = solve(values)
    if in_path is not None:
        stem = os.path.splitext(os.path.basename(in_path))[0]
        os.makedirs(output_dir, exist_ok=True)
        out_path = os.path.join(output_dir, stem + ".out")
        with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
