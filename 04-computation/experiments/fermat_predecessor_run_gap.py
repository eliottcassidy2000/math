"""Exact small-quotient sieve for fermat-predecessor-run-gap.md."""
from math import isqrt

R = 5040
R0 = 720
BOUND = 65536
PRIMES = (3, 5, 7, 11, 13, 17, 19, 29, 31, 37, 41, 43, 61, 71, 73, 97,
          109, 113, 127, 151, 181, 211, 241, 257, 281, 331, 337, 421, 433,
          577, 631, 673, 1009, 1321, 1429, 2017, 2521, 3361, 4481, 5153,
          5419, 13441, 14449, 21169)


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def phase(n, p):
    return pow(2, 1 << (n - 1), p)


def model(n, p, delta):
    x = phase(n, p)
    a = (x*x + 1) % p
    squares = {t*t % p for t in range(p)}
    inv = pow(a, -1, p)
    pattern = sum(1 << t for t in range(p) if t*a % p in squares)
    rep = (BOUND + p) // p + 1
    word = pattern * (((1 << (p*rep)) - 1) // ((1 << p) - 1))
    return (x + delta) * inv % p, word


def sieve():
    check(len(PRIMES) == len(set(PRIMES)) == 44)
    check(pow(2, 32, R) == pow(2, 44, R))
    for p in PRIMES:
        check(all(p % d for d in range(2, isqrt(p) + 1)))
        check(pow(2, R, p) == 1)
    small = [p for p in PRIMES if pow(2, R0, p) == 1]
    rest = [p for p in PRIMES if p not in small]
    check(len(small) == 24)
    old_hits = []
    for n in range(33, 45):
        prefixes = hits = 0
        for delta in (-1, 1):
            models = {p: model(n, p, delta) for p in PRIMES}
            for sign in (-1, 1):
                masks = [(1 << (BOUND + 1)) - 1] * R0
                for p in small:
                    c, word = models[p]
                    offset = sign * c % p
                    for j in range(R0):
                        if masks[j]:
                            masks[j] &= word >> offset
                        offset = offset * 2 % p
                for j0, mask in enumerate(masks):
                    if not mask:
                        continue
                    prefixes += mask.bit_count()
                    for j in range(j0, R, R0):
                        left = mask
                        for p in rest:
                            if p == 21169:
                                old_hits.append((n, delta, sign, j, left.bit_count(),
                                                 (left & -left).bit_length() - 1))
                            c, word = models[p]
                            left &= word >> (sign * c * pow(2, j, p) % p)
                            if not left:
                                break
                        hits += left.bit_count()
        print(n, "prefixes", prefixes, "hits", hits)
        check(hits == 0, n)
    check(old_hits == [(39, -1, 1, 16, 1, 22337)])
    for p in PRIMES:
        x = phase(39, p)
        y = 22337 * (x*x + 1) + (1 << 16) * (x - 1)
        check((pow(y, (p-1)//2, p) == p-1) == (p == 21169))


def controls():
    # The small prime controls actually have roots in the omitted band.
    for n in (3, 4):
        k = 1 << n
        m = k // 2
        x = 1 << m
        p = x*x + 1
        L = (p - 1) // (4*k)
        y = pow(3, L//2, p)
        targets = {s * (1 << j) * (x + d) % p: (s, j, d)
                   for s in (-1, 1) for d in (-1, 1) for j in range(m)}
        check(len(targets) == 2*k)
        count = 0
        for j in range(1, 8*k, 2):
            t = pow(y, j, p)
            r = min(t, p-t)
            s, i, d = targets[r*r % p]
            q, rem = divmod(r*r - s * (1 << i) * (x + d), p)
            check(rem == 0)
            count += (0 <= q <= BOUND)
        check(count > 0)
        print("prime control", n, "small quotients", count)


if __name__ == "__main__":
    controls()
    sieve()
