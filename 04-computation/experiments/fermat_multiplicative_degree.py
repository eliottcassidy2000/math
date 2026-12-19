"""Exact small quotient check for multiplicative difference witnesses."""
from functools import lru_cache
from math import comb, gcd, isqrt

# Partial trial factors of the Fermat numbers. The final cofactor is inferred.
DIVISORS = {
    5: [641],
    6: [274177],
    7: [59649589127497217],
    8: [1238926361552897],
    9: [2424833, 7455602825647884208337395736200454918783366342657],
}

# Split the larger p-1 certificates. Neither primality nor completeness
# of these trial factors is assumed.
EXTRA = (31618624099079, 10608557, 25353082741699, 82488781,
         1143290228161321, 594163, 40644377, 17338437577121,
         173897, 1746751, 12088361983, 1392542208042011209)


@lru_cache(None)
def certify(p):
    """Trial division at the leaves and full p-1 order certificates."""
    if not (p > 1):
        raise AssertionError()
    if p < 100000:
        if not (all(p % d for d in range(2, isqrt(p) + 1))):
            raise AssertionError()
        return
    rest = p - 1
    factors = []
    for q in (*range(2, 50000), *EXTRA):
        if rest % q == 0:
            factors.append(q)
            while rest % q == 0:
                rest //= q
    if rest > 1:
        factors.append(rest)
    for q in factors:
        certify(q)
        # The order of a mod any prime dividing p contains the full
        # q-part of p-1. Thus every prime dividing p is at least p.
        if not (any(pow(a, p-1, p) == 1 and
                   gcd(pow(a, (p-1)//q, p) - 1, p) == 1
                   for a in range(2, 100))):
            raise AssertionError((p, q))


def coordinate(p, size):
    """Local cyclic quotient of order size, oriented by first nonsquare."""
    a = next(j for j in range(2, p) if pow(j, (p-1)//2, p) == p-1)
    exp = (p - 1) // size
    read = {pow(a, exp*j, p): j for j in range(size)}
    if not (len(read) == size):
        raise AssertionError()
    return lambda x: read[pow(x, exp, p)]


def check(n):
    k = 1 << n
    P = (1 << k) + 1
    J = (1 << (k//2)) + 1
    rest = P
    for p in DIVISORS[n]:
        rest, rem = divmod(rest, p)
        if not (rem == 0):
            raise AssertionError()
    primes = DIVISORS[n] + [rest]
    if not (len(primes) == len(set(primes))):
        raise AssertionError()
    for p in primes:
        certify(p)
    v = [((p-1) & (1-p)).bit_length()-1 for p in primes]
    s = min(v) - n - 2
    if not (s >= 0):
        raise AssertionError()
    m = 1 << s
    size = 2*m
    chars = [coordinate(p, size) for p in primes]
    if not ([f(J) for f in chars] == [m if w == min(v) else 0 for w in v]):
        raise AssertionError()
    if not (sum(f(J) for f in chars) % size == 0):
        raise AssertionError()
    c = chars[v.index(min(v))]
    coeff = c(3) * pow(sum(f(3) for f in chars), -1, size) % size

    def phase(x):
        return (c(x) - coeff * sum(f(x) for f in chars)) % size

    if not ((phase(2), phase(3), phase(J)) == (0, 0, m)):
        raise AssertionError()
    phase_counts = [0] * size
    hits = 0
    for j in range(2, k-1):
        x = 1 + (1 << j)
        a, b = phase(x), phase(J*x)
        if not (b == a ^ m):
            raise AssertionError()
        if not (phase(3*x) == a and phase(3*x*pow(4, -1, P) % P) == a):
            raise AssertionError()
        phase_counts[a] += 1
        hits += (a >> s) + (b >> s)
    if not (hits == k-3):
        raise AssertionError()
    # Enumerate all Boolean functions on the reduced quotient. The
    # elementary directions generate all multiplicative differences.
    d = len(primes) - 1
    points = size**d
    if not (points <= 4):
        raise AssertionError()
    neighbors = [[x + stride if x//stride % size < size-1
                  else x - (size-1)*stride for x in range(points)]
                 for stride in (size**i for i in range(d))]

    def degree(f):
        layer = {f}
        for h in range(d*size + 1):
            layer = {tuple(g[x] ^ g[t[x]] for x in range(points))
                     for g in layer for t in neighbors}
            if not any(any(g) for g in layer):
                return h
        raise AssertionError()

    space = odd = 0
    for word in range(1 << points):
        f = tuple(word >> x & 1 for x in range(points))
        deg = degree(f)
        if deg <= m:
            space += 1
            toggle = {f[x] ^ f[x ^ m] for x in range(points)}
            if not (len(toggle) == 1):
                raise AssertionError()
            if 1 in toggle:
                if not (deg == m):
                    raise AssertionError()
                odd += 1
    dim = comb(m + d, d)
    if not (space == 1 << dim and 2*odd == space):
        raise AssertionError()
    print(f"F{n}: depths {v}, degree {m}, dimension {dim}, "
          f"witnesses {odd}, original mark phases {phase_counts}")


if __name__ == '__main__':
    for n in DIVISORS:
        check(n)
