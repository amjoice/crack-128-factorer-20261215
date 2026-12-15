#!/usr/bin/env python3
"""Fast factorer for batches of integers up to 2**62 - 1.

Pipeline per number:
  1. Strip prime factors <= 1000 with one gcd against their primorial
     (the gcd runs in C; segment primorials locate the factors present).
  2. Perfect-square / perfect-cube checks and a few Fermat steps
     (catches close prime pairs instantly).
  3. Deterministic Miller-Rabin for 64-bit integers (pow() runs in C).
  4. For composites: a short Pollard-Brent slice (finds small factors),
     then one Pollard p-1 stage with exponent lcm(1..3000) evaluated by
     a single C-level pow(), then Brent to completion with restarts.

Brent's inner loop is unrolled and the batch product defers its modular
reduction to every fourth step, which is measurably faster in CPython
than the textbook form.
"""

import os
import sys
from math import gcd, isqrt, prod


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(2, limit + 1) if flags[i]]


_PRIMES_1000 = _sieve(1000)
_PRIMORIAL_1000 = prod(_PRIMES_1000)
# Segment primorials: to extract the small factors present in a gcd
# result, only trial-divide the segments that share a factor with it.
_SEGMENTS = []
for _i in range(0, len(_PRIMES_1000), 16):
    _chunk = _PRIMES_1000[_i : _i + 16]
    _SEGMENTS.append((prod(_chunk), _chunk))

_P_MINUS_1_EXPONENT = None


def _p_minus_1_exponent():
    """lcm(1..3000), built lazily on the first hard composite."""
    global _P_MINUS_1_EXPONENT
    if _P_MINUS_1_EXPONENT is None:
        powers = []
        for p in _sieve(3000):
            pp = p
            while pp * p <= 3000:
                pp *= p
            powers.append(pp)
        _P_MINUS_1_EXPONENT = prod(powers)
    return _P_MINUS_1_EXPONENT


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64."""
    if n < 4759123141:
        bases = (2, 7, 61) if n >= 3215031751 else (2, 3, 5, 7)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def _brent(n, c, y):
    """Pollard rho with Brent cycle search, as a generator.

    Yields the current window size r after each unsuccessful phase so
    the caller can interleave other methods; returns a nontrivial
    factor, or None if this polynomial/seed should be abandoned.
    """
    g = 1
    r = 1
    q = 1
    x = y
    ys = y
    while g == 1:
        x = y
        if r >= 8:
            for _ in range(r >> 3):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            k = 0
        else:
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            if lim >= 4:
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
            else:
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
            g = gcd(q, n)
            k += lim
        if g == 1:
            yield r
            r <<= 1
            if r > 1 << 19:
                return None
    if g == n:
        # The batch product caught both factors (or a full cycle):
        # replay the last batch one step at a time.
        for _ in range(1000):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        else:
            return None
        if g == n:
            return None
    return g


def _find_factor(n):
    """Return a nontrivial factor of composite n."""
    c = 1
    gen = _brent(n, c, 2)
    # Short Brent slice first: cheaply removes factors up to ~10**6.
    try:
        while next(gen) < 512:
            pass
    except StopIteration as done:
        if done.value:
            return done.value
        gen = None
    if gen is not None:
        # One Pollard p-1 stage; the huge exponent is handled by C pow().
        exponent = _p_minus_1_exponent()
        g = gcd(pow(2, exponent, n) - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            g = gcd(pow(3, exponent, n) - 1, n)
            if 1 < g < n:
                return g
    # Brent to completion, restarting with a fresh polynomial if a
    # seed ever proves unlucky.
    while True:
        if gen is None:
            c += 2
            gen = _brent(n, c, 2 + c)
        try:
            while True:
                next(gen)
        except StopIteration as done:
            if done.value:
                return done.value
            gen = None


def factorize(n, cache):
    """Sorted list of prime factors of n (with multiplicity)."""
    hit = cache.get(n)
    if hit is not None:
        return hit
    out = []
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        g = gcd(m, _PRIMORIAL_1000)
        if g > 1:
            for segment, chunk in _SEGMENTS:
                if gcd(g, segment) > 1:
                    for p in chunk:
                        if g % p == 0:
                            while m % p == 0:
                                out.append(p)
                                m //= p
                            g //= p
                            if g == 1:
                                break
                    if g == 1:
                        break
            if m == 1:
                continue
        if m < 1000000:
            # No prime factor <= 1000 remains, so m itself is prime.
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if m >= 1000000000:
            cube = round(m ** (1.0 / 3.0))
            while (cube + 1) ** 3 <= m:
                cube += 1
            while cube ** 3 > m:
                cube -= 1
            if cube ** 3 == m:
                stack.append(cube)
                stack.append(cube)
                stack.append(cube)
                continue
        if _is_prime(m):
            out.append(m)
            continue
        # A few Fermat steps: instant when the factors are close.
        a = root + 1
        factor = None
        for _ in range(16):
            t = a * a - m
            b = isqrt(t)
            if b * b == t and a - b > 1:
                factor = a - b
                break
            a += 1
        if factor is None:
            factor = _find_factor(m)
        stack.append(factor)
        stack.append(m // factor)
    out.sort()
    result = tuple(out)
    cache[n] = result
    return result


def _parse_numbers(data):
    values = [int(tok) for tok in data.split()]
    if not values:
        return []
    count = values[0]
    if len(values) - 1 >= count:
        return values[1 : 1 + count]
    if len(values) == 1:
        return values
    return values[1:]


def _render(numbers, cache):
    lines = [
        " ".join(map(str, factorize(n, cache))) for n in numbers
    ]
    return "\n".join(lines) + ("\n" if lines else "")


def main(argv):
    cache = {}
    if len(argv) >= 3:
        with open(argv[1], "rb") as fh:
            numbers = _parse_numbers(fh.read())
        with open(argv[2], "w") as fh:
            fh.write(_render(numbers, cache))
        return 0
    input_dir = "/input"
    names = []
    if os.path.isdir(input_dir):
        names = sorted(
            name for name in os.listdir(input_dir) if name.endswith(".in")
        )
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(input_dir, name), "rb") as fh:
                numbers = _parse_numbers(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(_render(numbers, cache))
        return 0
    numbers = _parse_numbers(sys.stdin.buffer.read())
    sys.stdout.write(_render(numbers, cache))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
