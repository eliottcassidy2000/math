"""Exact stabilizer polynomials from the repository's order-eight tournament bank."""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

BANK = Path(__file__).resolve().parents[3] / "session212/cycle-spectrum/tournaments8.txt"


def automorphisms(rows):
    """Backtrack only on images with matching degree and earlier incidences."""
    n = len(rows)
    degree = [row.bit_count() for row in rows]
    options = [[j for j in range(n) if degree[i] == degree[j]] for i in range(n)]

    def extend(images, used):
        i = len(images)
        if i == n:
            yield tuple(images)
            return
        for j in options[i]:
            if used >> j & 1:
                continue
            if all((rows[i] >> h ^ rows[j] >> image) & 1 == 0
                   for h, image in enumerate(images)):
                yield from extend(images + [j], used | 1 << j)

    return list(extend([], 0))


def partition(parts, n):
    """Transitive closure of equality constraints, as canonical bit masks."""
    blocks = [1 << i for i in range(n)]
    for mask in parts:
        new_blocks = []
        for block in blocks:
            if block & mask:
                mask |= block
            else:
                new_blocks.append(block)
        blocks = new_blocks + [mask]
    return tuple(sorted(blocks))


def orbit_partition(g):
    return partition((1 << i | 1 << j for i, j in enumerate(g)), len(g))


def union_polynomial(events, n):
    """Probability of at least one equality event as a polynomial in 1/q."""
    terms = {}
    for event in sorted(set(events)):
        update = Counter({event: 1})
        for previous, weight in terms.items():
            update[partition(previous + event, n)] -= weight
        for shape, weight in update.items():
            terms[shape] = terms.get(shape, 0) + weight
            if not terms[shape]:
                del terms[shape]
    coefficients = Counter()
    for shape, weight in terms.items():
        coefficients[n - len(shape)] += weight
    return {k: v for k, v in sorted(coefficients.items()) if v}


def measurements(rows):
    n = len(rows)
    group = automorphisms(rows)
    shapes = {orbit_partition(g) for g in group}
    shapes.discard(tuple(1 << i for i in range(n)))
    autonomous = set()
    for triple in combinations(range(n), 3):
        mask = sum(1 << i for i in triple)
        if (all((rows[i] & mask).bit_count() == 1 for i in triple)
            and all((rows[i] & mask) in (0, mask) for i in range(n) if i not in triple)):
            autonomous.add(mask)
    assert len(autonomous) == sum(n - len(s) == 2 for s in shapes)
    assert sum(mask.bit_count() for mask in autonomous) == (sum(autonomous)).bit_count()
    # An element belongs to the independent triangle rotations precisely
    # when each of its moved cycles is one of the autonomous triangles.
    extra = {s for s in shapes if any(b.bit_count() > 1 and b not in autonomous for b in s)}
    index4 = {s for s in extra if n - len(s) == 4}
    five = sum(any(b.bit_count() == 5 for b in s) for s in index4)
    a, b, c = len(autonomous), five, len(index4) - five
    assert all(sorted(x.bit_count() for x in s if x.bit_count() > 1) in ([5], [3, 3]) for s in index4)
    union = union_polynomial(shapes, n)
    outside = union_polynomial(extra, n)
    assert union.get(2, 0) == a
    assert outside.get(4, 0) == b + c
    assert union.get(4, 0) == b + c - a * (a - 1) // 2
    assert all(k % 2 == 0 for k in union.keys() | outside.keys())
    return (a, b, c), union, group


def circulant(n, offsets):
    return [sum(1 << ((i + step) % n) for step in offsets) for i in range(n)]


def direct_colors(group, q):
    n = len(group[0])
    identity = tuple(range(n))
    others = [g for g in group if g != identity]
    return sum(any(all(col[i] == col[g[i]] for i in range(n)) for g in others)
               for col in product(range(q), repeat=n))


def main():
    spectrum = defaultdict(int)
    for line in BANK.read_text().splitlines():
        rows = tuple(map(int, line.split()))
        key, _, _ = measurements(rows)
        spectrum[key] += 1
    assert sum(spectrum.values()) == 6880
    print("Order-eight classes by (autonomous triangles, five-cycles, paired rotations)")
    print(dict(sorted(spectrum.items())))
    for name, rows in (
        ("cyclic triangle", circulant(3, (1,))),
        ("cyclic five", circulant(5, (1, 2))),
        ("Paley seven", circulant(7, (1, 2, 4))),
        ("round seven", circulant(7, (1, 2, 3))),
    ):
        key, coefficients, group = measurements(rows)
        for q in (2, 3):
            expected = sum(v * q ** (len(rows) - k) for k, v in coefficients.items())
            assert expected == direct_colors(group, q)
        print(name, "aut", len(group), "counts", key, "survival polynomial", coefficients)
    # Unbounded-arity control: a single checksum on r ordered triangles.
    for r in range(2, 6):
        for mask in range(1 << r):
            available = mask.bit_count()
            compatible = sum(
                sum(word) % 3 == 0 and all(x == 0 or mask >> i & 1 for i, x in enumerate(word))
                for word in product(range(3), repeat=r))
            assert compatible == 3 ** max(0, available - 1)
    print("Checksum control: all 60 erasure patterns for 2 through 5 triples.")


if __name__ == "__main__":
    main()
