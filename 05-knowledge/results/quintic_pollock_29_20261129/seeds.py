"""Minimum five-vertex seeds for circuit-controlled sixth-vertex extensions."""
from functools import cache
from itertools import combinations, permutations
from pathlib import Path

CATALOG = Path(__file__).resolve().parents[3] / 'session212' / 'cycle-levels'


def rows(n):
    return [tuple(map(int, s.split())) for s in (CATALOG / f'classes{n}.rows').read_text().splitlines()]


def code(edges, order):
    return sum(int(edges(i, j)) << k for k, (i, j) in enumerate(combinations(order, 2)))


def arc(r):
    return lambda i,j: r[i] >> j & 1


def class_ids(reps, n):
    result = {}
    for idx, r in enumerate(reps):
        for p in permutations(range(n)):
            key = code(arc(r), p)
            assert result.setdefault(key, idx) == idx
    assert len(result) == 2**(n*(n-1)//2)
    return result


@cache
def height(r):
    return sum(all(r[i] >> j & 1 for i,j in zip(p, p[1:])) for p in permutations(range(len(r))))


def append(r, m):
    n = len(r)
    return tuple(bits | ((1 - (m >> i & 1)) << n) for i, bits in enumerate(r)) + (m,)


def minimum(families, indices, total):
    for k in range(len(indices)+1):
        covers = [ids for ids in combinations(indices, k)
                  if set().union(*(families[i] for i in ids)) == total]
        if covers:
            return covers
    return []


def main():
    fives, sixes = rows(5), rows(6)
    five_ids, six_ids = class_ids(fives, 5), class_ids(sixes, 6)
    supports = [{six_ids[code(arc(append(r,m)),range(6))] for m in range(32)} for r in fives]
    heights = [{height(sixes[j]) for j in support} for support in supports]
    all_classes, all_heights = set(range(56)), set(map(height,sixes))
    invariant_rule = lambda i,j: ((j-i) // 5) % 5 in (1,2) if i%5==j%5 else (j-i)%5 in (1,2)
    quintic = {five_ids[code(invariant_rule, s)] for s in combinations(range(25), 5)}
    for i,r in enumerate(fives):
        print('five-site ID, height, extension classes', i, height(r), len(supports[i]))
    for name, indices in [('all', range(12)), ('quintic', sorted(quintic))]:
        print(name, 'seed IDs', list(indices))
        for key, reads, universe in [('classes',supports,all_classes), ('heights',heights,all_heights)]:
            attained = set().union(*(reads[i] for i in indices))
            solutions = minimum(reads, indices, attained)
            print(key, 'attained',len(attained),'missing',sorted(universe - attained),
                  'min',len(solutions[0]),'minimum covers',solutions)
    r5 = tuple(sum(1 << ((i+d) % 5) for d in (1,2)) for i in range(5))
    print('carousel apex cases', [(m,six_ids[code(arc(append(r5,m)),range(6))],height(append(r5,m)))
                                 for m in (0,1,3,5,7,11,15,31)])


if __name__ == '__main__':
    main()
