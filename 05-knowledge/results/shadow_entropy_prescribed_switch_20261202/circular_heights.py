"""Enumerate all nontransitive locally transitive shapes up to a height cutoff."""
import argparse
from functools import cache
from itertools import permutations
from math import comb


def cyclic(word):
    return min(word[i:] + word[:i] for i in range(len(word)))


def end_counter(t):
    """Last maximal transitive-block run, using exact (unclamped) integers."""
    incoming = [tuple((i-r) % t for r in range(1, (t+1)//2)) for i in range(t)]

    @cache
    def ends(sizes):
        row = []
        for i, size in enumerate(sizes):
            count = 0
            for taken in range(1, size+1):
                previous = sizes[:i] + (size-taken,) + sizes[i+1:]
                if any(previous):
                    old = ends(previous)
                    count += comb(size, taken) * sum(old[j] for j in incoming[i])
                else:
                    count += 1
            row.append(count)
        return tuple(row)

    return ends


def vertex_counter(t):
    """Independent recurrence deleting one specific final vertex at a time."""
    @cache
    def ends(sizes):
        result = []
        for i, a in enumerate(sizes):
            if not a:
                result.append(())
                continue
            smaller = sizes[:i] + (a-1,) + sizes[i+1:]
            if not any(smaller):
                result.append((1,))
                continue
            previous = ends(smaller)
            count = sum(sum(previous[j]) for j in range(t) if 0 < (i-j) % t <= t//2)
            local = [count]
            for earlier in previous[i]:
                count += earlier
                local.append(count)
            result.append(tuple(local))
        return tuple(result)

    return ends


def downset(limit):
    t = 3
    while True:
        ends = end_counter(t)
        vertices = vertex_counter(t)
        def height(word):
            h = sum(ends(word))
            assert h == sum(sum(block) for block in vertices(word))
            return h

        ones = (1,) * t
        base = height(ones)
        if base > limit:
            yield t, base, {}
            ends.cache_clear()
            vertices.cache_clear()
            return
        current = {ones}
        entries = {}
        while current:
            candidates = set()
            for word in current:
                entries[word] = height(word)
                for i, a in enumerate(word):
                    candidates.add(cyclic(word[:i] + (a+1,) + word[i+1:]))
            current = set()
            for word in candidates:
                if sum(word) > (limit-1).bit_length() + 1:
                    continue
                if all(cyclic(word[:i] + (a-1,) + word[i+1:]) in entries
                       for i, a in enumerate(word) if a > 1):
                    if height(word) <= limit:
                        current.add(word)
        yield t, base, entries
        ends.cache_clear()
        vertices.cache_clear()
        t += 2


def literal_height(word):
    labels = [i for i, size in enumerate(word) for _ in range(size)]
    t = len(word)

    def beats(u, v):
        if labels[u] == labels[v]:
            return u < v
        return 0 < (labels[v]-labels[u]) % t <= t//2

    return sum(all(beats(i, j) for i, j in zip(order, order[1:]))
               for order in permutations(range(len(labels))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shapes", action="store_true",
                        help="print only the 526 cyclic run words, one per line")
    args = parser.parse_args()
    matches = {65537: [], 458759: []}
    controls = 0
    attained = set()
    types = 0
    for t, base, entries in downset(458759):
        if not args.shapes:
            maximum = max(map(sum, entries), default=0)
            print(f"t={t:2}  carousel={base:9}  types={len(entries):3}  maximum_order={maximum}")
        for word, height in sorted(entries.items()):
            attained.add(height)
            types += 1
            if height in matches:
                matches[height].append(word)
            if args.shapes:
                print(*word)
            if sum(word) <= 7:
                assert literal_height(word) == height
                controls += 1
            assert height >= 2**(sum(word)-2) + 1
            assert (height == 2**(sum(word)-2) + 1) == (t == 3 and word[:2] == (1, 1))
    assert (types, len(attained)) == (526, 329)
    assert sorted(h for h in attained if h % 65537 == 0) == [65537]
    assert matches == {65537: [(1, 1, 16)], 458759: []}
    if not args.shapes:
        print("matches", matches, "literal controls", controls)


if __name__ == "__main__":
    main()
