"""Independent permutation checks of the constructions in TRIPLING.md."""
from collections import Counter
from itertools import permutations
from math import isqrt


def paths(out, omit=()):
    vertices = [i for i in range(len(out)) if i not in omit]
    return (p for p in permutations(vertices)
            if all(out[u] & (1 << v) for u, v in zip(p, p[1:])))


def extend(out, mask):
    bit = 1 << len(out)
    return tuple(row if mask & (1 << i) else row | bit
                 for i, row in enumerate(out)) + (mask,)


def count(out, omit=()):
    return sum(1 for _ in paths(out, omit))


def pell_control():
    # Compare the descent parametrization to every candidate input t <= 100000.
    cutoff = 100000
    direct = []
    for t in range(1, cutoff + 1, 2):
        u = isqrt(3*t*t + 6)
        if u*u == 3*t*t + 6:
            direct.append((t, u))
    generated = []
    t, y = 1, 1
    while t <= cutoff:
        generated.append((t, 3*y))
        t, y = 2*t + 3*y, t + 2*y
    assert direct == generated
    print('Leg pairs for actual degree tripling:', direct[:4])


def ordered_square():
    base = (2, 40, 3, 5, 15, 29)
    high = extend(base, 48)
    assert count(base) == 19
    assert Counter(p.index(6) for p in paths(high)) == dict(enumerate((12,18,24,22,25,15,17)))
    # Take the cycle on 0,1,2, pointing into the seven-site factor on 3,...,9.
    tail = sum(1 << i for i in range(3,10))
    full = tuple(a | tail for a in (2,4,1)) + tuple(a << 3 for a in high)
    heights = [count(full, omit) for omit in ((2,9), (9,), (2,), ())]
    assert heights == [19,57,133,399]
    print('Two named insertions on ten vertices:', heights)
    spine = tuple(sum(1 << j for j in range(i+1,7)) for i in range(7))
    assert count(extend(spine, (1<<0) | (1<<3) | (1<<4))) == 63


def strong_example():
    old = (78,116,120,114,97,1,32)
    new = extend(old, 46)
    module = {1,2,3}
    for out, expected in [(old,(9,10,0)), (new,(31,78,24))]:
        assert all(i in module or len({(out[i] >> j) & 1 for j in module}) == 1
                   for i in range(len(out)))
        assert all(out[i] & (1 << j) for i, j in ((1,2),(2,3),(3,1)))
        # A spanning cycle certifies strong connectivity.
        assert any(out[p[-1]] & (1 << p[0]) for p in paths(out))
        runs = Counter(sum(v in module and (i == 0 or p[i-1] not in module)
                           for i, v in enumerate(p)) for p in paths(out))
        assert tuple(runs[j] for j in (1,2,3)) == tuple(3*m for m in expected)
        assert count(out, (1,)) == sum(expected[:2])
        print('Strong height and triangle-orbit counts:', sum(runs.values()), expected)
    mask = 46
    trace = [count(new, (1,))]
    for site in (5,0,4):
        mask ^= 1 << site
        trace.append(count(extend(old,mask), (1,)))
    assert trace == [109,123,131,133]
    print('Three incident reversals after deletion:', trace)
    adjacent = (42,28,25,48,33,6)
    h = count(adjacent)
    assert (h, h*57, h*399) == (43,2451,17157)
    assert (99*99 + 3)//4 == h*57


if __name__ == '__main__':
    pell_control()
    ordered_square()
    strong_example()
