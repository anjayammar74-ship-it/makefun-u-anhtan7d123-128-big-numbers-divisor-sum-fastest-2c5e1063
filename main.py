import os
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Deterministic for every n < 2^64.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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


def rho(n):  # one nontrivial factor, by Brent's Pollard rho
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = 2
        x = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def add_factors(n, acc):
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        add_factors(root, sub)
        for p, e in sub.items():
            acc[p] = acc.get(p, 0) + 2 * e
        return
    if is_prime(n):
        acc[n] = acc.get(n, 0) + 1
        return
    d = rho(n)
    add_factors(d, acc)
    add_factors(n // d, acc)


def sigma(x):
    acc = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            acc[p] = acc.get(p, 0) + 1
            n //= p
        if n == 1:
            break
    add_factors(n, acc)
    total = 1
    for p, e in acc.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    name = next(f for f in os.listdir("/input") if f.endswith(".in"))
    with open("/input/" + name, "rb") as fh:
        data = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for value in data[1 : 1 + data[0]]:
        if value not in cache:
            cache[value] = str(sigma(value))
        lines.append(cache[value])
    out_path = "/output/" + name[:-3] + ".out"
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
