"""Signed parent ratios with at most 24 different child overlaps at a square clock.

Run python3 -B four_height_replay.py. Each displayed ratio g is its positive
representative in [2,(p-1)/2]. Grouping by h gives the exact child count.

For m=(p-1)/2 let Lambda consist of (x,y) with y=gx mod p. The m points with
1<=x<=m and |y|<=m have h distinct directions; this is the child-overlap
count since products of two short coordinates have twice their magnitude
less than p^2. Each direction has a unique ordinary primitive integer vector
in the positive half-square. If its sup norm is e its multiplicity is floor(m/e).

Let d be the shortest sup norm, so d >= 2 for a nonidentity signed parent.
Since all multiplicities are <=m/d, d<=h. Taking one shortest vector u,
every other primitive direction v has nonzero determinant divisible by p.
Consequently p<=2*d*||v|| and the multiplicity of v is <=floor(2*m*d/p)<=d-1.
Thus m<=m/d+(h-1)(d-1), or m<=d(h-1)<=h(h-1). The scan goes through the
slightly larger 2*24^2+1, including all candidates for h<=24.

The primary check counts ordinary primitive lattice points by gcd. As a second
implementation at all primes through 97, enumerate all positive reduced
fractions of bounded height and tally their signed parent ratios modulo p.
"""
from collections import defaultdict
from math import gcd, isqrt


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def visible_count_capped(p, ratio, cap):
    m = p // 2
    count = 0
    for x in range(1, m + 1):
        y = (ratio * x) % p
        count += gcd(x, min(y, p - y)) == 1
        if count > cap:
            break
    return count


def rational_counts(p):
    m = p // 2
    by_parent = [0] * (m + 1)
    for denominator in range(1, m + 1):
        inverse = pow(denominator, -1, p)
        for numerator in range(1, m + 1):
            if gcd(numerator, denominator) == 1:
                g = numerator * inverse % p
                by_parent[min(g, p - g)] += 1
    return by_parent


def main():
    cap = 24
    total = 0
    last_prime = None
    represented_primes = 0
    last_at_ten = None
    for p in range(5, 2 * cap**2 + 2):
        if not is_prime(p):
            continue
        pairs = [(g, visible_count_capped(p, g, cap)) for g in range(2, p // 2 + 1)]
        if p <= 97:
            control = rational_counts(p)
            assert all(h == min(cap + 1, control[g]) for g, h in pairs)
        by_height = defaultdict(list)
        for g, h in pairs:
            if h <= cap:
                by_height[h].append(g)
                total += 1
        if any(height <= 10 for height in by_height):
            last_at_ten = p
        if by_height:
            represented_primes += 1
            last_prime = p
            groups = '  '.join(f'h={h}: ' + ','.join(map(str, by_height[h]))
                               for h in sorted(by_height))
            print(f'p={p}  {groups}')
    assert last_at_ten == 37
    assert (last_prime, represented_primes, total) == (89, 22, 335)
    print(f'cap={cap}, last prime={last_prime}, primes={represented_primes}, ratios={total}')


if __name__ == '__main__':
    main()
