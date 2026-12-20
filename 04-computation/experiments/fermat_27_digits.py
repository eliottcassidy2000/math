"""Spatial unit probes and the signed perturbation of reversed base-4 words."""
from collections import Counter
from math import gcd


def check(test):
    if not test:
        raise ArithmeticError("failed spatial probe control")


def height(z, p):
    z %= p
    check(z != 0)
    return (z-1).bit_count() % 2


def digit_pairs(z, k):
    """Bits of z-1 in pairs, from least significant to most significant."""
    return [((z-1) >> i) & 3 for i in range(0, k, 2)]


def perturbations(a, b, k):
    """Here b has the reversed pairs. This part does not require ab=1."""
    m, p = k//2, 2**k+1
    current = a
    shortest = None
    for j in range(k):
        if current % 4 == 0 and current-1 >= 3*4**(m-1):
            digit = digit_pairs(current, k)
            if 0 in digit:
                r = digit.index(0)
                if shortest is None or r < shortest[0]:
                    shortest = r, j, current
        current = 4*current % p
    if shortest is None:
        return
    r, j, x = shortest
    t = b*pow(4, -j, p) % p
    d = digit_pairs(t, k)
    check(3*r <= m and d == digit_pairs(x, k)[::-1])
    for i in range(1, m-r+1):
        v = (1 if d[i-1] == 3 else -1) * 4**i
        yield (1 + 3*t + v) % p, (x + 3 + v*x) % p


def select(a, k, forbidden=None, compact=False):
    """A fixed proposed sign has already been absorbed in a. No heights used."""
    p = 2**k+1
    b = pow(a, -1, p)
    base = [1, b]
    if forbidden is not None:
        forbidden %= 2*k

    def probes(index):
        return [(pow(2, j, p)+b) % p for j in index
                if j % (2*k) != forbidden and gcd(pow(2, j, p)+b, p) == 1]

    da, db = digit_pairs(a, k), digit_pairs(b, k)
    for sign, slots in ((1, da), (-1, db)):
        if all(d in (0, 3) for d in slots):
            continue
        for i, d in enumerate(reversed(slots), 1):
            if d not in (1, 2):
                continue
            j = (sign*(2*i + k*(d == 1))) % (2*k)
            if j != forbidden:
                neighbor = j-1 if (j+1) % (2*k) == forbidden else j+1
                if compact:
                    other = (pow(2, -j, p)*b if sign == 1 else pow(2, j, p)*a) % p
                    odd_valuation = ((other & -other).bit_length()-1) % 2
                    return "transition", base + probes([neighbor if odd_valuation else j])
                return "transition", base + probes([j, neighbor])
        # A lone mixed pair already has odd total popcount.
        return "one mixed", base

    for i, (d, e) in enumerate(zip(reversed(da), db), 1):
        if d != e:
            j = 2*i-1
            return "reflection", base + probes([j+k if j == forbidden else j])

    for r, unused in perturbations(a, b, k):
        if gcd(r, p) == 1:
            return "perturbation", base + [r]
    return "rotation", base


def verify(a, k, forbidden=None):
    p = 2**k+1
    tag, sites = select(a, k, forbidden)
    check(len(sites) <= 4 and all(gcd(r, p) == 1 for r in sites))
    bits = [height(a*r, p) ^ height(r, p) for r in sites]
    check(any(bits) == (a not in rotations[k]))
    short_tag, short = select(a, k, forbidden, compact=True)
    check(short_tag == tag and len(short) <= 3 and set(short) <= set(sites))
    short_bits = [height(a*r, p) ^ height(r, p) for r in short]
    check(any(bits) == any(short_bits))
    return tag, short_bits


def formal(k):
    m, p = k//2, 2**k+1
    counts = Counter()
    for mask in range(2**m):
        a = 1 + sum(3*4**i for i in range(m) if mask >> i & 1)
        b = 1 + sum(3*4**(m-1-i) for i in range(m) if mask >> i & 1)
        if a in rotations[k]:
            continue
        hits = list(perturbations(a, b, k))
        check(3*len(hits) >= 2*m)
        for u, v in hits:
            check(height(u, p) == 0 and height(v, p) == 1)
        counts[len(hits)] += 1
    return sum(counts.values()), sum(size*num for size, num in counts.items())


if __name__ == "__main__":
    rotations = {2**n: {pow(4, j, 2**(2**n)+1) for j in range(2**n)}
                 for n in range(3, 13)}
    for k in (8, 16):
        totals = Counter()
        for a in range(1, 2**k+1):
            for forbidden in (None, k, k-1):
                tag, bits = verify(a, k, forbidden)
                totals[tag] += 1
        print("width, selector tests", k, sum(totals.values()), dict(totals))
    for k in (8, 16, 32):
        print("width, formal reversals, signed witnesses", k, *formal(k))
    for n in range(3, 13):
        k = 2**n
        p, j = 2**k+1, 1+2**(k//2)
        y = pow(3, 2**k//(8*k), p)
        c = pow(y, 4, p)
        labels = [y*y*pow(j, -1, p) % p, 2*c % p, c*c % p]
        signatures = []
        for i, a in enumerate(labels):
            if i == 0:
                a = (a << height(a, p)) % p
            tag, bits = verify(a, k, [None, k-1, k][i])
            signatures.append(''.join(map(str, bits)))
        print("F", n, *signatures)
