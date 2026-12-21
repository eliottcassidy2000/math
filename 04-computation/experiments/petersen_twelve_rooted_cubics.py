"""Exact integer certificates for the diameter paths in the a=11+10t, b=2 family."""

from itertools import combinations, permutations
from math import comb

NAMES = range(5)
PAIRS = list(combinations(NAMES, 2))
PERMS = list(permutations(NAMES))
MASKS = [0, 11, 5, 9, 2, 4, 8, 10, 12, 40, 41, 76]
SPLITS = [(6, -4, j) for j in range(7)] + [(4, 6, j) for j in range(5)]
# Number of occurrences at parameter t is 1 + t * EXTRA[i].
EXTRA = [1]*5 + [0, 0] + [1]*5


def require(test, context):
    if not test:
        raise ValueError(context)


def signs(mask):
    v = [[0]*5 for _ in NAMES]
    for bit, (i, j) in enumerate(PAIRS):
        v[i][j] = 2*((mask >> bit) & 1)-1
        v[j][i] = -v[i][j]
    return v


def edges(x, y, j):
    a = 0
    for step in [1]*j + [2 if y > 0 else -2]*abs(y) + [1]*(x-j):
        b = (a+step) % 5
        yield a, b
        a = b


def coefficients(v, split):
    """Five coefficient vectors for twice the normalized cubic."""
    x, y, j = split
    base = list(edges(x, y, j))
    out = [[0]*4 for _ in NAMES]
    for names in PERMS:
        def arrow(i, j):
            return v[names[i]][names[j]]

        r = sum(arrow(i, j) for i, j in base)
        lap = sum(arrow(i, (i+1) % 5) + (1 if y > 0 else -1)*arrow(i, (i+2) % 5)
                  for i in NAMES)
        for k in range(4):
            out[names[0]][k] += comb(3, k)*r**(3-k)*lap**k
    for a, b, c, d in out:
        require(d == 0 and a % 48 == b % 24 == c % 24 == (b+c) % 48 == 0, out)
    return [tuple(z//24 for z in row) for row in out]


def evaluate(poly, t):
    n = sum(z*t**i for i, z in enumerate(poly))
    require(n % 2 == 0, (poly, t))
    return n//2


def spectrum(table, split_index, t, modulus=None):
    values = [evaluate(row, t) for row in table[split_index]]
    return tuple(sorted(v % modulus if modulus else v for v in values))


def collisions(data, t, modulus=None):
    pairs = []
    for i in range(12):
        seen = {}
        for mask, table in data.items():
            key = spectrum(table, i, t, modulus)
            if key in seen:
                pairs.append((i, seen[key], mask))
            seen[key] = mask
    return pairs


def pooled(table):
    return [tuple(sum(table[i][root][k] + (EXTRA[i]*table[i][root][k-1] if k else 0)
                      for i in range(12)) for k in range(4)) for root in NAMES]


def shifted(poly):
    """Coefficients in u=t-1."""
    return tuple(sum(z*comb(i, k) for i, z in enumerate(poly) if i >= k)
                 for k in range(4))


def maxima(data):
    winners, at_zero = [], []
    for m, table in data.items():
        rows = pooled(table)
        best = max(rows, key=lambda row: row[::-1])
        require(all(all(x >= y for x, y in zip(shifted(best), shifted(row)))
                    for row in rows), (m, rows))
        require(all(z % 2 == 0 for z in best), best)
        winners.append(best)
        zero = max(evaluate(row, 0) for row in rows)
        at_zero.append(zero)
        print(m, zero, tuple(z//2 for z in best))
    require(len(set(at_zero)) == 12, at_zero)
    for u, v in combinations(winners, 2):
        bound = abs(u[0]-v[0])//2
        require(bound > 0 and all(evaluate(u, t) != evaluate(v, t)
                                  for t in range(1, bound+1)), (u, v))


def geometry():
    # Addresses indexed by a centered digit and a matching.
    lift = (0, 1, 57, -57, -1)
    for z in (1, 2, 4, 3):
        distances = []
        for m in (-z, -2*pow(z, -1, 5), 2*pow(z, -1, 5)):
            u = (lift[z]+30*lift[m % 5]) % 125
            lee = min(abs(x)+abs(y) for x in range(-10, 11) for y in range(-10, 11)
                      if (x+57*y-u) % 125 == 0)
            distances.append(min(u, 125-u, lee+2))
        require(distances == ([12, 10, 11] if z in (1, 4) else [12, 11, 10]), z)
    # Fix two names 3 and 4. Complement of a pentagon takes the other shore.
    all_edges = frozenset(PAIRS)
    cycles = set()
    for i, k, j in permutations(range(3)):
        w = (3, 4, i, k, j, 3)
        cycle = frozenset(tuple(sorted(e)) for e in zip(w, w[1:]))
        cycles.update((cycle, all_edges-cycle))
    require(len(cycles) == 12, cycles)


def main():
    geometry()
    seen, data = set(), {}
    for m in MASKS:
        v = signs(m)
        orbit = {sum((v[s[i]][s[j]] > 0) << k for k, (i, j) in enumerate(PAIRS))
                 for s in PERMS}
        require(min(orbit) == m and not seen.intersection(orbit), m)
        seen.update(orbit)
        data[m] = [coefficients(v, w) for w in SPLITS]
    require(len(seen) == 1024, len(seen))

    # Literal path read beyond the base, including repeated split residues.
    for t in (1, 5):
        for m in (5, 40):
            v = signs(m)
            for base, (x, y) in ((0, (6+5*t, -4-5*t)), (7, (4+5*t, 6+5*t))):
                for j in range(x+1):
                    direct = coefficients(v, (x, y, j))
                    require([evaluate(row, 0) for row in direct] ==
                            [evaluate(row, t) for row in data[m][base+j % 5]], (t, m, j))

    max_abs = max(abs(evaluate(poly, 0)) for table in data.values()
                  for rows in table for poly in rows)
    require(max_abs == 55, max_abs)
    failures = [(t, pair) for t in range(4*max_abs+1) for pair in collisions(data, t)]
    require(failures == [(5, (8, 5, 40))], failures)
    print("unique exceptional parameter, representative and masks", failures)
    print("exception", spectrum(data[5], 8, 5))
    bad = [m for m in range(2, 2*max_abs+1) if collisions(data, 0, m)]
    require(bad == list(range(2, 32))+[33, 36, 39, 41, 44, 45, 55, 69], bad)
    print("bad moduli at 125", bad)
    print("mask, pooled maximum at 0, coefficients for t >= 1")
    maxima(data)


if __name__ == "__main__":
    main()
