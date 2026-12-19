"""Exact finite probes for the symbolic doubled-table formula, Python 3.10+.

Upper witnesses use all short binary denominators. Lower witnesses are
ordinary finite-field specializations of the matrix, without the lifting
theorem. A pair of matching witnesses certifies the symbolic rank.
"""

from itertools import product


def field():
    # x is primitive modulo x^8 + x^4 + x^3 + x^2 + 1.
    powers = [1]
    for _ in range(255):
        x = powers[-1] << 1
        powers.append(x ^ (0x11D if x & 256 else 0))
    assert powers[-1] == 1 and len(set(powers[:-1])) == 255
    logs = {x: j for j, x in enumerate(powers[:-1])}
    mul = [bytes(powers[(logs[a] + logs[b]) % 255] if a and b else 0
                 for b in range(256)) for a in range(256)]
    inv = [0] + [powers[255 - logs[a]] for a in range(1, 256)]
    return mul, inv


MUL, INV = field()


def packed(bits):
    return sum(bit << j for j, bit in enumerate(bits))


def joint_cost(c, d):
    """Enumerate denominators at each possible unsaturated order."""
    n = len(c)
    center = packed(c)
    adjacent = center & (center >> 1)
    best = d
    for j in range((d - 1) // 2 + 1):
        for s in range(1, 1 << (j + 1), 2):
            u = v = 0
            while s:
                shift = (s & -s).bit_length() - 1
                u ^= center << shift
                v ^= adjacent << shift
                s &= s - 1
            # First failed equation bounds usable length for this s.
            residual = (u >> j) | ((v >> j) << 1)
            if residual:
                m = min(n, j + (residual & -residual).bit_length() - 1)
            else:
                m = n
            best = min(best, 2 * j + n - m)
    return best


def specialized_rank(c, d, t, lam):
    n = len(c)
    g = list(c)
    e = bytes((lam if a else 0) ^ (a & b) for a, b in zip(c, c[1:]))
    i, power = 1, t
    while i < n:
        product_row = MUL[power]
        for j in range(n - i):
            g[i + j] ^= product_row[e[j]]
        i *= 2
        power = MUL[t][MUL[power][power]]
    square = [0] * n
    square[::2] = [MUL[a][a] for a in g[:(n + 1) // 2]]
    pivots = {}
    for i in range(n - d + 1):
        row = bytes(g[i:i + d] + square[i:i + d])
        for j in range(2 * d):
            if a := row[j]:
                if j not in pivots:
                    pivots[j] = row.translate(MUL[INV[a]])
                    break
                multiple = pivots[j].translate(MUL[a])
                row = bytes(x ^ y for x, y in zip(row, multiple))
        if len(pivots) == 2 * d:
            break
    return len(pivots)


def controls(d):
    n = 12 * d + 2
    for length in range(1, 6):
        for word in product((0, 1), repeat=length):
            yield ([1, 1] + list(word) * n)[:n]
    for word in ((0,), (1,), (0, 1), (0, 1, 1), (0, 1, 0, 0, 1)):
        for lag in range(1, d + 1):
            c = ([1, 1] + list(word) * n)[:n]
            c[-lag] ^= 1
            yield c
    # Singleton Rule 30, encoded with the left neighbor at lower bit index.
    row = 1 << n
    c = []
    for _ in range(n):
        c.append((row >> n) & 1)
        row = (row << 1) ^ (row | (row >> 1))
    yield c


def main():
    hostile = ([1, 1] + [0, 0, 0, 0, 1] * 29)[:146]
    assert specialized_rank(hostile, 12, 2, 3) == 23
    assert specialized_rank(hostile, 12, 2, 4) == 24
    total = full = odd = 0
    for d in (1, 2, 3, 4, 8, 12, 16):
        for c in controls(d):
            e = joint_cost(c, d)
            rank = specialized_rank(c, d, 2, 4)
            assert rank == d + e, (d, e, rank, c)
            total += 1
            full += e == d
            odd += e < d and e % 2
    print(f"{total} cases, {full} full, {odd} unsaturated with odd excess")


if __name__ == "__main__":
    main()
