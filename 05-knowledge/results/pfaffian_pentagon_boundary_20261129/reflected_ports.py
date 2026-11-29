"""Exact paired heights when two port neighborhoods on a transitive exterior are prescribed."""
from collections import defaultdict
from itertools import product


def runs(a, b):
    """Read the exterior in transitive order, assigning each site to one increasing run."""
    state = {(0, 0, False): 1}
    for x, y in zip(a, b):
        nxt = defaultdict(int)
        for (left, middle, right), count in state.items():
            # The first run must end at a site beating a.
            nxt[1 + x, middle, right] += count
            # The middle run must start after a, and end before b.
            if middle or x:
                nxt[left, 1 + y, right] += count
            # The last run must start after b.
            if right or y:
                nxt[left, middle, True] += count
        state = nxt
    empty = sum(v for (l, m, r), v in state.items() if l != 2 and m == 0)
    occupied = sum(v for (l, m, r), v in state.items() if l != 2 and m == 1)
    return empty, occupied


def flip_heights(a, b):
    ab, middle_ab = runs(a, b)
    ba, middle_ba = runs(b, a)
    common = middle_ab + middle_ba
    return common + ab, common + ba


def ports(s):
    end = tuple(1 - x for x in reversed(s))
    return s + (1, 0, 1, 1) + end, s + (1, 1, 0, 1) + end


def weights(a):
    n = len(a)
    return [1 + sum(2 ** (i - j - 2) * a[j] for j in range(i - 1))
            + sum(2 ** (j - i - 2) * (1 - a[j]) for j in range(i + 2, n))
            for i in range(n)]


if __name__ == '__main__':
    for k in range(10):
        centers = set()
        for s in product((0, 1), repeat=k):
            a, b = ports(s)
            lo, hi = flip_heights(a, b)
            assert hi == lo + 2
            assert sum((x-y)*w for x,y,w in zip(a,b,weights(a))) == 1
            centers.add(lo + 1)
        print(k, len(centers), min(centers), max(centers))
    assert {x % 128 for x in centers} == set(range(0, 128, 2))
    for k in range(1, 12):
        h1 = 54 - 250*2**k + 128*3**k + 298*4**k - 388*6**k + 162*9**k
        h2 = 2 + 80*2**k + 202*4**k
        assert flip_heights(*ports((1,) * k)) == (h1 - 1, h1 + 1)
        assert flip_heights(*ports((1,) + (0,) * k)) == (h2 - 1, h2 + 1)
    print("Closed-form midpoints verified at k = 1 through 11.")
    # Here positions follow decreasing exterior labels in the two six-site examples.
    assert flip_heights((1,0,0,0), (0,0,0,1)) == (15,17)
    assert flip_heights((1,1,1,0), (0,1,0,1)) == (27,29)
