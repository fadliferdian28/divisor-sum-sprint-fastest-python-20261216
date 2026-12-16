import os
from math import gcd, isqrt

# Small primes below 1000, sieved once at start; their product lets one
# C-speed gcd strip every small factor of a number at once.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\0\0"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\0" * len(_sieve[_i * _i :: _i])
SMALL = [i for i in range(1000) if _sieve[i]]
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases, exact for every n below 2^64.
BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    # Caller has stripped factors below 1000, so n is coprime to them.
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = BASES64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def brent(n, c, r_cap):
    """Pollard rho, Brent cycle search, batched gcd.

    Returns a proper factor, or None if the search radius passes r_cap
    (r_cap 0 means no cap) or the cycle closes without a factor.
    """
    y = 2
    r = 1
    q = 1
    g = 1
    ys = y
    x = y
    while g == 1:
        if r_cap and r > r_cap:
            return None
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            cnt = 0
            for _ in range(lim):
                y = (y * y + c) % n
                q *= x - y
                cnt += 1
                if cnt == 8:
                    q %= n
                    cnt = 0
            q %= n
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                return g if g < n else None
    return g


# Pollard p-1 data, built lazily on first use: stage 1 exponent is
# lcm(1..5000); stage 2 walks the primes in (5000, 100000] by their gaps.
_pm1 = None


def _pm1_data():
    global _pm1
    if _pm1 is None:
        n = 100000
        sieve = bytearray(b"\x01") * (n + 1)
        sieve[0:2] = b"\0\0"
        for i in range(2, 317):
            if sieve[i]:
                sieve[i * i :: i] = b"\0" * len(sieve[i * i :: i])
        from itertools import compress

        primes = list(compress(range(n + 1), sieve))
        exp = 1
        for p in primes:
            if p > 5000:
                break
            pe = p
            while pe * p <= 5000:
                pe *= p
            exp *= pe
        stage2 = [p for p in primes if p > 5000]
        gaps = [stage2[i + 1] - stage2[i] for i in range(len(stage2) - 1)]
        _pm1 = (exp, stage2[0], gaps, sorted(set(gaps)))
    return _pm1


def pollard_pm1(n):
    exp, first, gaps, ugaps = _pm1_data()
    a = pow(2, exp, n)
    g = gcd(a - 1, n)
    if g > 1:
        return g if g < n else None
    gp = {d: pow(a, d, n) for d in ugaps}
    b = pow(a, first, n)
    q = 1
    cnt = 0
    for i in range(len(gaps) + 1):
        if i:
            b = b * gp[gaps[i - 1]] % n
        q *= b - 1
        cnt += 1
        if cnt == 64:
            g = gcd(q % n, n)
            if g > 1:
                return g if g < n else None
            q = 1
            cnt = 0
    g = gcd(q % n, n)
    return g if 1 < g < n else None
def split(n):
    """One proper factor of composite n (coprime to primes below 1000)."""
    # A short rho run first: cheap when the smallest factor is modest.
    g = brent(n, 1, 2048)
    if g:
        return g
    g = pollard_pm1(n)
    if g:
        return g
    c = 1
    while True:
        g = brent(n, c, 0)
        if g:
            return g
        c += 1


def factor_into(n, mult, out):
    """Add prime exponents of n (scaled by mult) into dict out."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        factor_into(r, mult * 2, out)
        return
    # Cube check: float root is within a couple of units at this size.
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == n:
            factor_into(cand, mult * 3, out)
            return
    if is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    g = split(n)
    factor_into(g, mult, out)
    factor_into(n // g, mult, out)


def sigma(x):
    fac = {}
    n = x
    if gcd(n, PRIMORIAL) > 1:
        for p in SMALL:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                if n == 1:
                    break
    if n > 1:
        factor_into(n, 1, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(os.listdir(in_dir))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(tok) for tok in data[1:]]
    cache = {}
    lines = []
    for x in nums:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
