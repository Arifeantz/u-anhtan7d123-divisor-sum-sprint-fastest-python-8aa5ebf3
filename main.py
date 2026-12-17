import os
from math import cbrt, gcd, isqrt, prod

# Trial division by every prime up to 1009 in one gcd against their
# primorial: gcd(x, PRIMORIAL) reveals exactly the distinct small prime
# factors of x, which are then divided out with their exponents.
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
          137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197,
          199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271,
          277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353,
          359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
          439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
          521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
          607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677,
          683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769,
          773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859,
          863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953,
          967, 971, 977, 983, 991, 997, 1009)
PRIMORIAL = prod(PRIMES)
# m -> 0 if m is prime, else a nontrivial factor of m (reused across inputs)
cache = {}


def is_prime(n):
    # Deterministic Miller-Rabin, tiered by size. Callers guarantee n has
    # no prime factor <= 1009 and n >= 1013**2, so every base is below n.
    #   n < 4,759,123,141: bases 2, 7, 61 (Jaeschke)
    #   n < 1,122,004,669,633: bases 2, 13, 23, 1662803 (Jaeschke)
    #   otherwise: the seven Sinclair bases, exact below 2**64
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1122004669633:
        bases = (2, 13, 23, 1662803)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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
    # Pollard's rho with Brent's cycle search; the gcd is batched over
    # 128 steps. Starting from x**2 + 2 (not the classic x**2 + 1 from 2,
    # which stalls on some inputs); on failure the constant is bumped.
    c = 2
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance r cheap steps first: the return to x modulo a factor
            # is then caught in the next r steps whenever the cycle length
            # there is at most 2r, so r only has to reach half of it.
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                q = 1
                for _ in range(128 if r - k > 128 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r += r
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def add(m, mult, fac):
    # Record the prime factorisation of m (no prime factor <= 1009) into
    # fac, with every exponent scaled by mult. Perfect squares are split
    # by isqrt, so prime squares and fourth powers never reach rho.
    if m < 1026169:  # 1013**2: a composite would have a factor <= 1009
        fac[m] = fac.get(m, 0) + mult
        return
    d = cache.get(m)
    if d is not None:
        if d == 0:
            fac[m] = fac.get(m, 0) + mult
        else:
            add(d, mult, fac)
            add(m // d, mult, fac)
        return
    r = isqrt(m)
    if r * r == m:
        cache[m] = r
        add(r, mult + mult, fac)
        return
    # A perfect cube's root is below 2**21, where the float cube root
    # rounds to the exact integer; the integer check makes it safe.
    r = round(cbrt(m))
    if r * r * r == m:
        cache[m] = r
        add(r, mult + mult + mult, fac)
    elif is_prime(m):
        cache[m] = 0
        fac[m] = fac.get(m, 0) + mult
    else:
        d = rho(m)
        cache[m] = d
        add(d, mult, fac)
        add(m // d, mult, fac)


def sigma(n):
    out = 1
    m = n
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                out *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
                g //= p
                if g == 1:
                    break
        if g > 1:  # the leftover of the gcd is a single prime factor
            e = 0
            while m % g == 0:
                m //= g
                e += 1
            out *= g + 1 if e == 1 else (g ** (e + 1) - 1) // (g - 1)
    if m > 1:
        fac = {}
        add(m, 1, fac)
        for p, e in fac.items():
            out *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
    return out


ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = next(f for f in os.listdir(ind) if f.endswith(".in"))
with open(ind + "/" + name, "rb") as fh:
    data = list(map(int, fh.read().split()))
seen = {}
lines = []
for x in data[1:1 + data[0]]:
    if x not in seen:
        seen[x] = sigma(x)
    lines.append(str(seen[x]))
with open(outd + "/" + name[:-3] + ".out", "w") as fh:
    fh.write("\n".join(lines) + "\n")
