"""Check two-endpoint flip identities directly by ordered paths on at most five vertices."""
from functools import cache
from itertools import combinations, permutations


@cache
def exterior_edges(n):
    return tuple(combinations(range(n), 2))


@cache
def heights(n, mask, a, b, subset):
    """Arc bit one directs from smaller to larger in the exterior, port bit one means outgoing."""
    sites = tuple(i for i in range(n) if subset >> i & 1) + (n, n + 1)
    edges = exterior_edges(n)

    def arc(i, j):
        if i >= n:
            return (a if i == n else b) >> j & 1
        if j >= n:
            return 1 - arc(j, i)
        return ((mask >> edges.index(tuple(sorted((i, j)))) & 1) ^ (i > j))

    h = [0, 0]
    for path in permutations(sites):
        allowed = [True, True]
        for i, j in zip(path, path[1:]):
            if min(i, j) >= n:
                allowed[i == n] = False
            elif not arc(i, j):
                break
        else:
            for flip in (0, 1):
                h[flip] += allowed[flip]
    return tuple(h)


def gain(n, mask, a, b, subset):
    before, after = heights(n, mask, a, b, subset)
    return after - before


def run():
    for n in range(1, 4):
        full = (1 << n) - 1
        stop = full + 1
        for mask in range(1 << len(exterior_edges(n))):
            for a in range(stop):
                values = [gain(n, mask, a, b, full) for b in range(stop)]
                weights = [(values[0] - values[1 << i]) // 2 for i in range(n)]
                assert min(weights) >= 1
                for b in range(stop):
                    expected = 2 * sum(((a >> i & 1) - (b >> i & 1)) * w
                                       for i, w in enumerate(weights))
                    assert values[b] == expected
                    for i, j in combinations(range(n), 2):
                        if b & ((1 << i) | (1 << j)):
                            continue
                        second = [tuple(heights(n, mask, a, t, full)) for t in
                                  (b, b | (1 << i), b | (1 << j), b | (1 << i) | (1 << j))]
                        curv = [h0 - h1 - h2 + h3 for h0, h1, h2, h3 in zip(*second)]
                        assert curv[0] == curv[1] <= 0
            for a, b, c, d in combinations(range(stop), 4):
                pairings = ((a, b, c, d, 1), (a, c, b, d, -1), (a, d, b, c, 1))
                assert sum(sign * gain(n, mask, u, v, s) * gain(n, mask, w, x, full ^ s)
                           for u, v, w, x, sign in pairings for s in range(stop)) == 0
    for word, lower in (((), 1), ((1,), 3), ((2,), 3), ((1, 2), 9), ((2, 1), 13)):
        # Low bit is p_j -> a, high bit is p_j -> i.
        n = len(word) + 1
        i = n - 1
        mask = sum(1 << e for e, (x, y) in enumerate(exterior_edges(n))
                   if y != i or word[x] & 2)
        for bit in (0, 1):
            a = sum(1 << x for x, symbol in enumerate(word) if not symbol & 1) | (bit << i)
            b = a ^ (1 << i)
            expected = (lower, lower + 2) if bit else (lower + 2, lower)
            assert heights(n, mask, a, b, (1 << n) - 1) == expected
    pairs = tuple(combinations((0, 1, 2, 4), 2))
    vals = [gain(3, 0, a, b, 7) for a, b in pairs]
    assert vals == [-2, -2, -4, 0, 0, -2]
    print("All exteriors up to three vertices passed; full-set scalar example:", vals)


if __name__ == "__main__":
    run()
