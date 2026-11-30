"""Read the coefficient stream from BLUE.cpp; count both reflected marks."""
import sys
from collections import Counter

TARGET = 2**60 * (2**61 - 1)


def direct(mask, root, width):
    """Label the transitive block consecutively and count Hamilton orders."""
    owner = list(range(root)) + [root] * width + list(range(root + 1, 13))
    n = len(owner)
    out = [0] * n
    for i, a in enumerate(owner):
        for j in range(i + 1, n):
            gap = owner[j] - a
            backward = gap >= 2 and (mask >> (gap - 2)) & 1
            if backward:
                out[j] |= 1 << i
            else:
                out[i] |= 1 << j
    paths = [[0] * n for _ in range(1 << n)]
    for i in range(n):
        paths[1 << i][i] = 1
    for used, ends in enumerate(paths):
        for i, value in enumerate(ends):
            if value:
                available = out[i] & ~used
                while available:
                    bit = available & -available
                    available -= bit
                    paths[used | bit][bit.bit_length() - 1] += value
    return sum(paths[-1])


def main():
    counts = Counter()
    widths = Counter()
    hits = Counter()
    closest = {}
    full = Counter()
    full_closest = {}
    checked = set()
    for line in sys.stdin:
        mask, root, left, matching, *coeff = map(int, line.split())
        assert len(coeff) == 8 and 0 <= root <= 6
        assert max(j for j, c in enumerate(coeff) if c) == matching + 1
        assert all(coeff[j] % (1, 1, 1, 2, 6, 24, 120, 720)[j] == 0 for j in range(8))
        smaller = min(left, 12-left)
        assert smaller in (5, 6)
        orbit = 1 if root == 6 else 2
        counts[smaller, matching] += orbit
        persistent_inflation = not (mask & ((1 << (max(root, 12-root) - 1)) - 1))
        if persistent_inflation:
            assert left == root
            full[smaller, matching] += orbit
        if (smaller, matching) not in checked:
            for w in (1, 2):
                assert sum(a * j**w for j, a in enumerate(coeff)) == direct(mask, root, w)
            checked.add((smaller, matching))
        interval = range(39, 48) if smaller == 5 else range(37, 51)
        for w in interval:
            value = sum(a * j**w for j, a in enumerate(coeff))
            assert value > 0 and value % 2
            widths[smaller] += orbit
            hits[smaller] += orbit * (abs(value - TARGET) == 1)
            candidate = (abs(value-TARGET), mask, root, w, value-TARGET)
            if persistent_inflation and (smaller not in full_closest or candidate < full_closest[smaller]):
                full_closest[smaller] = candidate
            if smaller not in closest or candidate < closest[smaller]:
                closest[smaller] = candidate
    assert len(checked) == 3
    for smaller in (5, 6):
        print("smaller flank", smaller, "marks by matching", dict(sorted(
            (rank, n) for (size, rank), n in counts.items() if size == smaller
        )), "target readings", widths[smaller], "hits", hits[smaller])
        print("closest |H-E|, mask, root, width, H-E:", closest[smaller])
        print("persistent after inflation by matching", dict(sorted(
            (rank, n) for (size, rank), n in full.items() if size == smaller
        )), "closest", full_closest[smaller])


if __name__ == "__main__":
    main()
