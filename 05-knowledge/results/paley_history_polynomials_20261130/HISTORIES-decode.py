"""All 2,048 Golay cosets and their Paley one-vertex extension polynomials."""

from collections import Counter
from itertools import combinations, product
from math import comb


def binary():
    generator = sum(1 << i for i in (0, 2, 4, 5, 6, 10, 11))
    code = [0]
    for shift in range(12):
        code.extend([word ^ (generator << shift) for word in code])
    assert len(set(code)) == 4096
    assert min(word.bit_count() for word in code if word) == 7
    expected_sums = (66970694912, 66956502272, 66951341312, 66950051072)
    for radius in range(4):
        prototype = None
        for support in combinations(range(23), radius):
            error = sum(1 << i for i in support)
            histogram = Counter()
            for word in code:
                k = (word ^ error).bit_count()
                histogram[k * (23 - k) // 2] += 1
            if prototype is None:
                prototype = histogram
            assert histogram == prototype
        sums = [sum(n * u**r for u, n in prototype.items()) for r in range(5)]
        assert sums == [4096, 259072, 16451072, 1048043392, expected_sums[radius]]
        print(f"radius {radius}, {comb(23, radius)} cosets: {sorted(prototype.items())}")
    assert sum(comb(23, r) for r in range(4)) * len(code) == 1 << 23


def ternary():
    n = 11
    squares = {i*i % n for i in range(1, n)}
    shortened = {(0,) * n}
    for j in range(1, n):
        column = [int((i-j) % n in squares) - int(i in squares) for i in range(n)]
        shortened = {
            tuple((a + t*b) % 3 for a, b in zip(row, column))
            for row in shortened for t in range(3)
        }
    code = {tuple((v + t) % 3 for v in row) for row in shortened for t in range(3)}
    assert len(code) == 729 and min(sum(v != 0 for v in w) for w in code if any(w)) == 5
    assert len(shortened) == 243
    assert all(sum(a*b for a, b in zip(w, c)) % 3 == 0 for w in shortened for c in code)
    hexads = [w for w in shortened if sum(v != 0 for v in w) == 6]
    assert len(hexads) == 132
    for radius in range(3):
        prototype = None
        for support in combinations(range(n), radius):
            for values in product((1, 2), repeat=radius):
                error = dict(zip(support, values))
                negative = sum(sum(w[i]*v for i, v in error.items()) % 3 != 0 for w in hexads)
                assert negative == (0, 72, 90)[radius]
                histogram = Counter()
                for word in code:
                    k = sum((a + error.get(i, 0)) % 3 != 0 for i, a in enumerate(word))
                    histogram[k*(n-k)//2] += 1
                if prototype is None:
                    prototype = histogram
                assert histogram == prototype
        print(f"ternary radius {radius}, {comb(n, radius)*2**radius} cosets: {sorted(prototype.items())}")
    assert sum(comb(n, r)*2**r for r in range(3))*len(code) == 3**n


if __name__ == "__main__":
    binary()
    ternary()
