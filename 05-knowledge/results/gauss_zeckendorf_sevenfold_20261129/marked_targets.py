"""Vertex-simple cycle inventories for the six prescribed F1 tournament heights."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb

# Height, left parameter, right parameter. A row reconstructs every arc.
TARGETS = (
    (613567049, 3, 115822557),
    (4294969343, 73, 37888599),
    (4294969319, 1, 3778810044),
    (30064785233, 1, 21256812458),
    (34359740407, 1, 20223111347),
    (240518182849, 1, 196920560356),
)


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: {actual!r} != {expected!r}")


def masks(b, e):
    """L is the converse of a canonical core, R is canonical, x -> y is the seam."""
    x = (b - 1).bit_length()
    y = x + 1 + (e - 1).bit_length()
    rows = [0] * (y + 1)
    for i, j in combinations(range(y + 1), 2):
        if j < x:
            forward = True
        elif j == x:
            forward = bool((b - 1) >> i & 1)
        elif i <= x:
            forward = (i, j) == (x, y)
        elif j == y:
            forward = not ((e - 1) >> (i - x - 1) & 1)
        else:
            forward = False
        tail, head = (i, j) if forward else (j, i)
        rows[tail] |= 1 << head
    return rows, x, y


def has_arc(rows, i, j):
    return bool(rows[i] >> j & 1)


def count_subsequences(rows, start, end, vertices, parity):
    """Count start -> nonempty increasing subsequence -> end of the given parity."""
    prefix = [0, 0]
    answer = 0
    for v in vertices:
        ending = [prefix[1], prefix[0] + has_arc(rows, start, v)]
        if has_arc(rows, v, end):
            answer += ending[parity]
        for p in (0, 1):
            prefix[p] += ending[p]
    return answer


def inventory(b, e):
    rows, x, y = masks(b, e)
    left = list(range(x))
    right = list(range(y - 1, x, -1))
    return (count_subsequences(rows, x, x, left, 0),
            count_subsequences(rows, y, y, right, 0),
            count_subsequences(rows, y, x, right + left, 1))


def local_lengths(k):
    """All directed simple cycles in this block, by length."""
    v = k - 1
    lengths = Counter()
    for high in range(v.bit_length()):
        if v >> high & 1:
            for low in range(high):
                if not v >> low & 1:
                    gap = high - low - 1
                    for middle in range(gap + 1):
                        lengths[3 + middle] += comb(gap, middle)
    return lengths


def subset_lengths(k):
    """Empty subset or highest index at a set bit of k-1, by cardinality."""
    degrees = Counter({0: 1})
    for i in range((k - 1).bit_length()):
        if (k - 1) >> i & 1:
            for j in range(i + 1):
                degrees[1 + j] += comb(i, j)
    return degrees


def cross_lengths(b, e):
    lengths = Counter()
    for i, a in subset_lengths(b).items():
        for j, c in subset_lengths(e).items():
            if i + j:
                lengths[2 + i + j] += a * c
    return lengths


def odd_count(lengths):
    return sum(value for length, value in lengths.items() if length % 2)


def literal_controls(b, e):
    """Enumerate actual cyclic orders, odd-cycle packs, and Hamilton permutations."""
    rows, x, y = masks(b, e)
    n = len(rows)
    lengths = [Counter(), Counter(), Counter()]
    odd = []
    for k in range(3, n + 1):
        for vertices in combinations(range(n), k):
            for rest in permutations(vertices[1:]):
                p = (vertices[0],) + rest
                if not all(has_arc(rows, i, j) for i, j in zip(p, p[1:] + p[:1])):
                    continue
                if x in p and y in p:
                    kind = 2
                elif x in p:
                    kind = 0
                elif y in p:
                    kind = 1
                else:
                    raise ValueError("cycle avoids both roots")
                lengths[kind][k] += 1
                if k % 2:
                    odd.append(sum(1 << i for i in p))
    check(lengths, [local_lengths(b), local_lengths(e), cross_lengths(b, e)],
          f"all simple cycle lengths for {b,e}")
    a, c, d = inventory(b, e)
    check(tuple(map(odd_count, lengths)), (a, c, d), f"odd census for {b,e}")
    pairs = sum(not (s & t) for s, t in combinations(odd, 2))
    check(pairs, a * c, f"disjoint odd pairs for {b,e}")
    h = sum(all(has_arc(rows, i, j) for i, j in zip(p, p[1:]))
            for p in permutations(range(n)))
    check(1 + 2 * len(odd) + 4 * pairs, h, f"Hamiltonian permutations for {b,e}")


def main():
    count = 0
    for b, e in product(range(1, 9), repeat=2):
        literal_controls(b, e)
        count += 1
    print(f"All {count} F1 parameter pairs with 1 <= b,e <= 8 pass literal controls")
    print("height order C_left C_right C_cross disjoint_pairs")
    for height, b, e in TARGETS:
        a, c, d = inventory(b, e)
        check((a, c, d), tuple(map(odd_count, (local_lengths(b), local_lengths(e),
                                               cross_lengths(b, e)))), "bit polynomials")
        check(d, (b*e)//2, "odd mixed cycles")
        check((1 + 2*a)*(1 + 2*c) + 2*d, height, "prescribed count")
        print(height, len(masks(b, e)[0]), a, c, d, a*c)


if __name__ == "__main__":
    main()
