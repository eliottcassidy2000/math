"""Enumerate Petersen markings, matchings of the ten halves, and the prime residue tests."""
from collections import Counter
from itertools import combinations, permutations


def packet_marks():
    letters = tuple(range(5))
    addresses = frozenset(combinations(letters, 2))
    cycles = {(0,) + order for order in permutations(letters[1:])}

    def pentagon(cycle):
        return frozenset(tuple(sorted((cycle[i-1], cycle[i]))) for i in range(5))

    def split(cycle):
        half = pentagon(cycle)
        return frozenset((half, addresses - half))

    for c in cycles:
        assert all(sum(set(v).isdisjoint(w) for w in pentagon(c)) == 2 for v in pentagon(c))
        squared = tuple(c[2*i % 5] for i in range(5))
        assert pentagon(squared) == addresses - pentagon(c)
    assert len(cycles) == 24 and len(set(map(pentagon, cycles))) == 12
    assert len(set(map(split, cycles))) == 6
    origin = letters
    stabilizers = [sum(mark(c) == mark(origin) for c in cycles)
                   for mark in (lambda c: c, pentagon, split)]
    assert stabilizers == [1, 2, 4]
    print("Cube rotation orbit sizes 24, 12, 6. Stabilizers", stabilizers)


def matchings(vertices):
    if not vertices:
        yield ()
        return
    left, *others = vertices
    for j, right in enumerate(others):
        for suffix in matchings(others[:j] + others[j+1:]):
            yield ((left, right),) + suffix


def shape(pairs):
    graph = [set() for _ in range(5)]
    for u, v in pairs:
        a, b = u//2, v//2
        graph[a].add(b)
        graph[b].add(a)
    pending, sizes = set(range(5)), []
    while pending:
        stack = [pending.pop()]
        size = 0
        while stack:
            new = graph[stack.pop()] & pending
            size += 1
            pending -= new
            stack.extend(new)
        sizes.append(size)
    return tuple(sorted(sizes))


def flag_types():
    counts = Counter(shape(m) for m in matchings(list(range(10))))
    assert len(counts) == 7 and sum(counts.values()) == 945
    five = {s: c * 6**(5-s.count(1)) for s, c in counts.items()}
    flags = {s: c * 6**5 for s, c in counts.items()}
    assert sum(five.values()) == 4636945 and sum(flags.values()) == 7348320
    for kind in sorted(counts):
        print(kind, counts[kind], five[kind], flags[kind])


def prime_bounds():
    small_primes = [7, 11, 13, 17, 19, 23, 29, 31]
    lower = {p: 32 % p + 25 % p for p in small_primes}
    assert min(lower.values()) == 8
    print("Fixed-neighbor lower bounds", lower)
    assert [(t, (t*t-1)//2, (t*t+1)//2, (t*t+3)//4) for t in (17,19,21)] == [
        (17,144,145,73), (19,180,181,91), (21,220,221,111)]


if __name__ == "__main__":
    packet_marks()
    flag_types()
    prime_bounds()
