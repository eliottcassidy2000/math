"""Reverse finite-XOR edits, enumerated by parity-prefix buckets."""
from collections import Counter
from math import comb


def extend(buckets, h):
    new = Counter()
    for (weight, residue), count in buckets.items():
        new[weight, residue] += count
        new_weight = weight + 1
        new[new_weight, (3 * residue + (1 << h)) % (3 ** new_weight)] += count
    return new


def offset(word, r):
    result = weight = 0
    for j in range(r):
        if word & (1 << j):
            result = 3 * result + (1 << j)
            weight += 1
    return weight, result


def prefix(n, r):
    word = 0
    for j in range(r):
        odd = n & 1
        word |= odd << j
        n = (3 * n + 1) // 2 if odd else n // 2
    return word, n


if __name__ == "__main__":
    buckets = Counter({(0, 0): 1})
    for r in range(1, 17):
        buckets = extend(buckets, r - 1)
        direct = Counter()
        for w in range(1 << r):
            k, b = offset(w, r)
            direct[k, b % (3 ** k)] += 1
        assert direct == buckets
        assert all(count <= 1 << (r-k) for (k, _), count in buckets.items())
        pairs = sum(c*c for c in buckets.values())
        assert pairs <= 3**r
        print(f"{r:2} bits: {len(buckets):5} buckets, {pairs:9} surviving ordered pairs / {4**r}")
    for d in (1, 3):
        for w in range(4):
            k, b = offset(w, 2)
            k2, b2 = offset(w ^ d, 2)
            assert k != k2 or (b - b2) % (3 ** k) != 0
    for m, r, offset_value, mask in ((8, 3, 4, 5), (16, 4, 2, 9)):
        for k in range(250):
            x = m*k + offset_value
            w, y = prefix(x, r)
            v, z = prefix(x+1, r)
            assert y == z and w ^ v == mask
