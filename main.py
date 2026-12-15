"""Sum of all positive divisors for up to 128 integers below 2^62.

Strategy: strip small prime factors (<= 1000) with one batch gcd against
their primorial, shortcut perfect squares and cubes, decide primality
with the deterministic Miller-Rabin bases for n < 2^64, split the rest
with Pollard's rho (Brent's cycle search, a gcd every 128 steps, the
next constant whenever a run closes without a factor), and multiply
the (p^(e+1) - 1) / (p - 1) terms. Results are cached, so a repeated
input costs nothing.
"""

import os
from math import gcd, isqrt, prod

# Sieve the primes up to 1000 and their product.
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1001:_i] = b"\x00" * ((1000 - _i * _i) // _i + 1)
PRIMES = [i for i in range(1001) if _sieve[i]]
PRIMORIAL = prod(PRIMES)

# Miller-Rabin bases that decide every n < 2^64 (Sinclair's set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def rho(n):
    """A nontrivial factor of the odd composite n (Pollard-Brent)."""
    c = 1
    while True:
        y, r, g = 2, 1, 1
        while g == 1:
            x, q = y, 1
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # the batch overshot: replay it one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this constant's cycle closed without a factor; retry


def collect(n, out):
    """Add the prime factorization of n into the dict out."""
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        collect(root, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    guess = round(n ** (1 / 3))
    for r in range(max(2, guess - 2), guess + 3):
        if r * r * r == n:
            sub = {}
            collect(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 3 * e
            return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    collect(d, out)
    collect(n // d, out)


def sigma(n):
    factors = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:  # only the primes dividing g can divide n
        for p in PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                g //= p  # the primorial is squarefree: g held p once
                factors[p] = e
                if g == 1 or n == 1:
                    break
    collect(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        numbers = list(map(int, f.read().split()))
    cache = {}
    lines = []
    for x in numbers[1:1 + numbers[0]]:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
