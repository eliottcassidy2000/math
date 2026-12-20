"""Orbit Hessians, Walsh laws and local probes for the four-height test."""
from collections import Counter
from itertools import product
from math import gcd, isqrt


def check(condition):
    if not condition:
        raise AssertionError("flip rank check failed")


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def formula(m, L):
    a = m & -m
    b = m//a
    g = gcd(b, L+3)
    rho = m-a-min(2, a)*(g-1)
    sign = -1 if a == 1 and (m//g) % 8 in (3, 5) else 1
    return rho, sign


def small(m, L):
    # All heights on a model cycle with a y-invariant origin.
    mask = (1 << m)-1

    def move(v, j):
        return (((v << m) | v) >> (j % m)) & mask

    def K(v):
        q = v ^ move(v, L//2)
        return (q & move(q ^ move(q, L), 3+L//2)).bit_count() & 1

    def polar(v):
        return move(v, 3) ^ move(v, -3) ^ move(v, 3+2*L) ^ move(v, -3-2*L)

    rho, sign = formula(m, L)
    check(rank(polar(1 << i) for i in range(m)) == rho)
    values = bytearray(K(v) for v in range(1 << m))
    bias = sign << (m-rho//2)
    check(len(values)-2*sum(values) == bias)
    shifts = (0, 1, move(1, -3), 1 ^ move(1, -3))
    hist = Counter(sum(values[v ^ d] << i for i, d in enumerate(shifts))
                   for v in range(1 << m))
    for s in range(16):
        total = sum((-1)**((word & s).bit_count())*count
                    for word, count in hist.items())
        phase, x = 0, 0
        for i, d in enumerate(shifts):
            if (s >> i) & 1:
                phase ^= (x & polar(d)).bit_count() & 1
                x ^= d
        mag = bias if s.bit_count() & 1 else len(values)*int(not polar(x))
        check(total == (-1)**phase*mag)


def local(d, M, r):
    m = M*d
    phi = (0, 2, 4, 2) + (0,)*(d//2-4)
    sites = [(6*i+d*(p+a)+j) % m for i, p in enumerate(phi)
             for a, j in product((0, 1), (0, 3))]
    idx = {x: i for i, x in enumerate(sites)}
    check(len(idx) == 2*d)
    rows = []
    for x in sites:
        row = 0
        for step in (3, -3, 3+d*r, -3-d*r):
            i = idx.get((x+step) % m)
            if i is not None:
                row ^= 1 << i
        rows.append(row)
    check(rank(rows) == 2*d)


def prime(p):
    return p > 1 and all(p % t for t in range(2, isqrt(p)+1))


def factors(n):
    t = 2
    while t*t <= n:
        if n % t == 0:
            yield t
            while n % t == 0:
                n //= t
        t += 1
    if n > 1:
        yield n


def five():
    p, q = 641, 6700417
    L = 1 << 25
    check(prime(p) and prime(q) and p*q == (1 << 32)+1)
    rank_total = 0
    for m0, phi in [(p, p-1), (q, q-1), (p*q, (p-1)*(q-1))]:
        H = {pow(2, i, m0) for i in range(64)}
        check(len(H) == 64 and pow(2, 64, m0) == 1)
        size = m = phi//len(H)
        for ell in factors(m):
            while m % ell == 0 and pow(3, m//ell, m0) in H:
                m //= ell
        check(pow(3, m, m0) in H)
        rho, sign = formula(m, L)
        rank_total += size//m * rho
        print("F5 additive order, cycle size, count, rank, sign",
              m0, m, size//m, rho, sign)
    check(rank_total == 67108032)
    print("F5 total rank and nullity", rank_total, 2*L-rank_total)


def probe(n):
    k = 1 << n
    P = (1 << k)+1
    L = (P-1)//(4*k)
    y = pow(3, L//2, P)
    B = 27*pow(y, 4, P) % P

    def h(x):
        return ((x % P)-1).bit_count() & 1

    def orbit(x):
        return min((x << i) % P for i in range(2*k))

    check(h(pow(27, -1, P)) == int(n % 3 == 2))
    side = int(n % 3 == 2) ^ h(B) ^ h(pow(B, -1, P))
    H, A = orbit(1), orbit(27)
    # Direct original product differences at all sites affected by e_H.
    shifts = [1, y] + [27*pow(y, j, P) for j in range(1, 5)]
    touched = {orbit(pow(c, -1, P)) for c in shifts}

    def value(x, a):
        v = []
        for c in shifts:
            z = x*c % P
            j = orbit(z)
            v.append(h(z) ^ (side & (j == A)) ^ (a & (j == H)))
        return (v[0] ^ v[1]) & (v[2] ^ v[3] ^ v[4] ^ v[5])

    derivative = sum(value(x, 0) ^ value(x, 1) for x in touched) & 1
    check(derivative == (orbit(B) != A))
    return str(side)


if __name__ == "__main__":
    for m, e in product(range(1, 19), range(5, 9)):
        small(m, 1 << e)
    print("72 model cycles, all 16 joint moments")
    count = 0
    for d, M in product((32, 64, 128), range(3, 32)):
        for r in range(1, M):
            if (M//gcd(M, r)) % 2:
                local(d, M, r)
                count += 1
    print("full rank marker controls", count)
    five()
    print("inverse-27 side bits F3..F10", "".join(probe(n) for n in range(3, 11)))
