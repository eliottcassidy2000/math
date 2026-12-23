"""Exact checks for the cut decoder, one-apex obstruction and content."""
from functools import lru_cache
from itertools import product
from math import factorial, gcd


def tiling(seed, defect):
    n = len(seed) + 2
    out = [0] * n
    chord = {}
    for i in range(n-1):
        out[i] |= 1 << (i+1)
    row = seed
    for span in range(2, n):
        for i, x in enumerate(row):
            j = i+span
            chord[i, j] = x
            if x:
                out[j] |= 1 << i
            else:
                out[i] |= 1 << j
        row = [x ^ y ^ defect for x, y in zip(row, row[1:])]
    cuts = []
    for k in range(n-1):
        cuts.append(tuple(chord[i, k+1] for i in range(k)) +
                    tuple(chord[k, j] for j in range(k+2, n)))
    return out, cuts


def apex_words(out):
    n = len(out)
    for a in range(n):
        rest = ((1 << n)-1) ^ (1 << a)
        order = sorted((i for i in range(n) if i != a),
                       key=lambda i: -(out[i] & rest).bit_count())
        if all(out[i] >> j & 1 for r, i in enumerate(order) for j in order[r+1:]):
            yield "".join(str((out[a] >> i) & 1) for i in order)


def covers(out):
    n = len(out)

    @lru_cache(None)
    def start(mask, i):
        rem = mask ^ (1 << i)
        if rem == 0:
            return 1
        return sum(start(rem, j) for j in range(n) if rem & out[i] & (1 << j))

    paths = [sum(start(mask, i) for i in range(n) if mask >> i & 1)
             for mask in range(1 << n)]

    @lru_cache(None)
    def split(mask, k):
        if k == 1:
            return paths[mask]
        if mask.bit_count() < k:
            return 0
        total = 0
        a = mask
        while a:
            total += paths[a] * split(mask ^ a, k-1)
            a = (a-1) & mask
        return total

    return [split((1 << n)-1, k) for k in range(1, n+1)]


def main():
    for n in range(3, 12):
        m = n-2
        counts = []
        for d in [0, 1]:
            seen = [set() for _ in range(n-1)]
            words = set()
            seeds = set()
            for x in product([0, 1], repeat=m):
                out, cuts = tiling(x, d)
                for visited, cut in zip(seen, cuts):
                    assert cut not in visited
                    visited.add(cut)
                if not d and any(x):
                    assert all(any(c) for c in cuts)
                for word in apex_words(out):
                    if word[0] == "1" and word[-1] == "0":
                        words.add(word)
                        seeds.add(x)
            counts.append((len(seeds), len(words)))
            if d == 0 and n == 5:
                assert "1010" in words
                assert "1010" in set(apex_words(tiling((0, 1, 0), 0)[0]))
            if d == 0 and n >= 6:
                assert words == {"1" + "0"*m, "1"*m + "0"}
                assert seeds == {(1,) + (0,)*(m-1), (0,)*(m-1) + (1,)}
            if d == 1 and n >= 6:
                assert not words
        print(n, "strong apex seeds and words by defect", counts)
        if n <= 9:
            f = covers(tiling((1,) + (0,)*(m-1), 0)[0])
            assert f[0] == 2**m+1
            assert gcd(*(factorial(j)*v for j, v in enumerate(f))) == (3 if n%2 else 1)


if __name__ == "__main__":
    main()



def test_stability():
    # Enumerate Hamilton paths by their left sets, including both endpoints.
    for n in range(3, 10):
        for inner in product((0, 1), repeat=n-2):
            w = (1,) + inner + (0,)
            t = sum(a != b for a, b in zip(w, w[1:]))
            e = min(sum(w[:i])+w[i:].count(0) for i in range(n+1))
            limit = t - max(w[0] != w[1], w[-2] != w[-1])
            for split in product((0, 1), repeat=n):
                left = [i for i, a in enumerate(split) if a]
                right = [i for i, a in enumerate(split) if not a]
                if (left and w[left[-1]]) or (right and not w[right[0]]):
                    continue
                path = left + [-1] + right

                def back(i, j):
                    x, y = path[i], path[j]
                    if x == -1:
                        return 1-w[y]
                    if y == -1:
                        return w[x]
                    return int(x > y)

                cost = sum(back(i, j) ^ back(i+1, j) ^ back(i, j-1)
                           for i in range(n+1) for j in range(i+3, n+1))
                if not left or not right:
                    assert cost == t - (w[-2] != w[-1] if left else w[0] != w[1])
                    assert cost >= limit
                else:
                    r = sum(i >= len(left) for i in left)
                    assert cost >= t+e-7-6*r+max(0, r-1)**2
    print("endpoint and interior defect bounds through 10 vertices")


if __name__ == "__main__":
    test_stability()
