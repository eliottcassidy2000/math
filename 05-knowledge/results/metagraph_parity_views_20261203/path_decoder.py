"""Recover path alignments from the two ordinary endpoint tournaments of a line.

Rows are bit masks of outgoing neighbors. A signature-separation failure
means that this particular algorithm gives no conclusion. On separated input
it returns every valid alignment, including an empty list for a nonedge.
"""
from collections import Counter
from itertools import combinations
from random import Random


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def score_masks(labels):
    buckets = [0] * len(labels)
    for v, degree in enumerate(labels):
        buckets[degree] |= 1 << v
    return buckets


def signatures(rows, buckets):
    active = [bucket for bucket in buckets if bucket]
    return [tuple((row & bucket).bit_count() for bucket in active) for row in rows]


def distance(a, b, cutoff=None):
    total = 0
    for x, y in zip(a, b):
        total += abs(x - y)
        if cutoff is not None and total > cutoff:
            break
    return total


def decode(rows, partner):
    """Return the certified minimum signature distance, then paths on source labels."""
    n = len(rows)
    if n < 3 or len(partner) != n:
        raise ValueError("supply two tournaments of the same order at least three")
    full = (1 << n) - 1
    for board in (rows, partner):
        if any(x < 0 or x & ~full or (x >> i) & 1 for i, x in enumerate(board)):
            raise ValueError("invalid tournament row")
        if any(((board[i] >> j) ^ (board[j] >> i)) & 1 == 0 for i, j in combinations(range(n), 2)):
            raise ValueError("each pair needs exactly one arrow")
    back = [full ^ (1 << i) ^ row for i, row in enumerate(partner)]
    degrees = [row.bit_count() for row in rows]
    other = [row.bit_count() for row in back]
    target = signatures(rows, score_masks(degrees))
    gap = min(distance(a, b) for a, b in combinations(target, 2))
    if gap <= 4:
        return gap, None
    options = {d: [v for v in range(n) if degrees[v] == d] for d in degrees}
    wanted = Counter(degrees)
    difference = Counter(other)
    difference.subtract(wanted)
    degree_pairs = set()
    for lo in set(other):
        for hi in set(other):
            if lo == n - 1 or hi == 0:
                continue
            delta = difference.copy()
            delta.subtract([lo, hi])
            delta.update([lo + 1, hi - 1])
            if not any(delta.values()):
                degree_pairs.add((lo, hi))
    bucket = score_masks(other)
    solutions = set()
    for s, ds in enumerate(other):
        for t, dt in enumerate(other):
            if s == t or (ds, dt) not in degree_pairs:
                continue
            corrected = bucket.copy()
            corrected[ds] ^= 1 << s
            corrected[ds + 1] ^= 1 << s
            corrected[dt] ^= 1 << t
            corrected[dt - 1] ^= 1 << t
            views = signatures(back, corrected)
            alignment = []
            for w, view in enumerate(views):
                d = other[w] + (w == s) - (w == t)
                match = next((v for v in options[d] if distance(view, target[v], 2) <= 2), None)
                if match is None:
                    break
                alignment.append(match)
            if len(set(alignment)) != n:
                continue
            arranged = [0] * n
            for w, v in enumerate(alignment):
                arranged[v] = sum(1 << alignment[z] for z in bits(back[w]))
            # Follow arcs directed out of the source vertex in T whose
            # direction changes in the transported converse of the partner.
            successors = [a & ~b for a, b in zip(rows, arranged)]
            if sum(row.bit_count() for row in successors) != n - 1:
                continue
            path, seen = [alignment[s]], {alignment[s]}
            while successors[path[-1]].bit_count() == 1:
                nxt = successors[path[-1]].bit_length() - 1
                if nxt in seen:
                    break
                path.append(nxt)
                seen.add(nxt)
            if len(path) == n and path[-1] == alignment[t]:
                solutions.add(tuple(path))
    return gap, sorted(solutions)


def make_example(n, seed, blue=False):
    rng = Random(seed)
    rows = [0] * n
    assigned = {}
    for i, j in combinations(range(n), 2):
        axis = (n - 1 - j, n - 1 - i)
        key = min((i, j), axis) if blue else (i, j)
        if key not in assigned:
            assigned[key] = j == i + 1 or bool(rng.getrandbits(1))
        a, b = (i, j) if assigned[key] else (j, i)
        rows[a] |= 1 << b
    partner = [(1 << n) - 1 ^ (1 << i) ^ row for i, row in enumerate(rows)]
    for i in range(n - 1):
        partner[i] ^= 1 << (i + 1)
        partner[i + 1] ^= 1 << i
    labels = list(range(n))
    rng.shuffle(labels)
    shuffled = [0] * n
    for i, row in enumerate(partner):
        shuffled[labels[i]] = sum(1 << labels[j] for j in bits(row))
    return rows, shuffled


if __name__ == "__main__":
    for n, seed, blue in [(80, 1729, False), (81, 113, True), (120, 30240, False)]:
        source, partner = make_example(n, seed, blue)
        gap, result = decode(source, partner)
        assert result == [tuple(range(n))], (n, gap)
        print(f"n={n}, blue={blue}, minimum signature distance={gap}: unique planted tiling recovered.")
    rows, _ = make_example(80, 1729)
    assert decode(rows, rows)[1] == []
    triangle = [2, 4, 1]
    assert decode(triangle, triangle)[1] is None
    print("A nonpartner and an uncertified small tournament give the two distinct failure outcomes.")
