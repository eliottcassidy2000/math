"""Exact witnesses for the three Keller sheets, induced square sums and path flip."""

from fractions import Fraction as F
from itertools import combinations, permutations
from math import isqrt


def square(q):
    q = F(q)
    return q >= 0 and all(isqrt(a) ** 2 == a for a in (q.numerator, q.denominator))


def check_induced(left, right):
    assert len(set(left + right)) == len(left) + len(right)
    assert all(q > 0 for q in left + right)
    for shore in (left, right):
        assert all(not square(a + b) for a, b in combinations(shore, 2))
    assert all(square(a + b) for a in left for b in right)


def keller(x, y, z):
    u = 1 + x * y
    return (u**3 * z + y**2 * u * (4 + 3*x*y),
            y + 3*x*u**2*z + 3*x*y**2*(4 + 3*x*y),
            2*x - 3*x**2*y - x**3*z)


def carrier_tournament(width, flipped, reverse_spacers=()):
    # Sites 0,1,2 are the three pins, 3 is the terminal, 4 onward are spacers.
    rows = [0] * (4 + width)

    def arc(u, v):
        rows[u] |= 1 << v

    arc(0, 1)
    arc(1, 2)
    if flipped:
        arc(2, 0)
    else:
        arc(0, 2)
    arc(3, 0)
    arc(3, 1)
    arc(2, 3)
    for s in range(4, len(rows)):
        for a in range(3):
            arc(a, s)
        arc(s, 3)
        for prev in range(4, s):
            if (prev - 4, s - 4) in reverse_spacers:
                arc(s, prev)
            else:
                arc(prev, s)
    assert all(((rows[u] >> v) ^ (rows[v] >> u)) & 1
               for u, v in combinations(range(len(rows)), 2))
    return rows


def paths(rows):
    return [p for p in permutations(range(len(rows)))
            if all((rows[a] >> b) & 1 for a, b in zip(p, p[1:]))]


def hamilton_count(rows):
    n = len(rows)
    end = [[0] * n for _ in range(1 << n)]
    for v in range(n):
        end[1 << v][v] = 1
    for mask, counts in enumerate(end):
        for v, count in enumerate(counts):
            if count:
                rest = rows[v] & ~mask
                while rest:
                    bit = rest & -rest
                    rest -= bit
                    end[mask | bit][bit.bit_length() - 1] += count
    return sum(end[-1])


def main():
    for d in (F(1), F(6), F(1254), F(3360)):
        points = [(F(0), F(0), -1/(4*d*d))]
        points.extend((s*d, -3*s/(2*d), 13/(2*d*d)) for s in (-1, 1))
        assert len(set(points)) == 3
        assert all(keller(*point) == (-1/(4*d*d), 0, 0) for point in points)
        assert keller(d, -1/d, 5/(d*d)) == (0, 2/d, 0)

    check_induced([F(1,5), F(31,5), F(61,5)], [F(1,20)])
    left, right = [3, 3363, 6723], [1, 2113, 9406]
    check_induced(left, right)
    print("Square roots across the two shores:",
          [[isqrt(a+b) for a in left] for b in right])

    for flipped in (False, True):
        one = len(paths(carrier_tournament(1, flipped)))
        two = sum(p.index(4) + 1 < p.index(5) for p in paths(carrier_tournament(2, flipped)))
        assert (one, two) == (11 + 2*flipped, 6)
        print("One and two ordered run templates:", one, two)
        assert hamilton_count(carrier_tournament(0, flipped)) == 5
        for width in range(1, 8):
            rows = carrier_tournament(width, flipped)
            assert hamilton_count(rows) == 6 * 2**width + (1 if flipped else -1)
        print("Six-site outgoing masks:", carrier_tournament(2, flipped))
    for width in range(8):
        lo, hi = (carrier_tournament(width, flip) for flip in (False, True))
        assert [(i, j) for i, j in combinations(range(len(lo)), 2)
                if (lo[i] ^ hi[i]) & (1 << j)] == [(0, 2)]
    # All eight orientations of three spacers. Enumerate two ordered path
    # slots independently, including the possibilities of an empty slot.
    for mask in range(8):
        flips = {pair for i, pair in enumerate(combinations(range(3), 2)) if mask & (1 << i)}
        base = carrier_tournament(3, False, flips)
        spacers = [row >> 4 for row in base[4:]]
        h = len(paths(spacers))
        b = 0
        for perm in permutations(range(3)):
            for split in range(4):
                slots = perm[:split], perm[split:]
                if all((spacers[i] >> j) & 1 for slot in slots for i, j in zip(slot, slot[1:])):
                    b += 1
        for flipped in (False, True):
            full = carrier_tournament(3, flipped, flips)
            assert hamilton_count(full) == 6*b + (h if flipped else -h)
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
