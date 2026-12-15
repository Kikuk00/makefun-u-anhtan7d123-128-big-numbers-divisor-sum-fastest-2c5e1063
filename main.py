from math import gcd, isqrt, prod
from os import environ, listdir, makedirs, path

# Trial divisors: 2 and the odd numbers below 256.
SMALL = (2,) + tuple(range(3, 256, 2))


def is_prime(n):
    # Deterministic Miller-Rabin for n < 2^64 (Sinclair's bases).
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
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


def rho(n):
    # Brent's Pollard rho; restart with the next c if it collapses to n.
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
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


def factor(n, out):
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    out = {}
    factor(n, out)
    return prod((p ** (e + 1) - 1) // (p - 1) for p, e in out.items())


def main():
    src = environ.get("MAKEFUN_INPUT_DIR", "/input")
    dst = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(src)[0]
    with open(path.join(src, name)) as f:
        data = f.read().split()
    nums = [int(t) for t in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for n in nums:
        if n not in cache:
            cache[n] = sigma(n)
        lines.append(str(cache[n]))
    makedirs(dst, exist_ok=True)
    with open(path.join(dst, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
