"""Word decoder for the first native metagraph gate, and literal finite controls."""
from collections import Counter, defaultdict
from itertools import permutations


def paths(n):
    def extend(remaining, prefix, last_size):
        if not remaining:
            yield prefix
        for size in range(1, remaining + 1):
            if size == last_size == 1:
                continue
            run = tuple(range(remaining - size, remaining))
            yield from extend(remaining - size, prefix + run, size)
    yield from extend(n, (), 0)


def read(path, q):
    return tuple((a + b) % q for a, b in zip(path, path[1:]))


def blue(word, n, q):
    return all((a + b - 2 * (n - 1)) % q == 0
               for a, b in zip(word, reversed(word)))


def decode(word, n, q):
    if q < n or q % 2 == 0 or n < 3 or len(word) != n - 1:
        raise ValueError("needs odd q >= n >= 3 and n-1 readings")
    starts = set()
    # Possible first three labels from the first at most three runs.
    for a in range(1, n + 1):
        if a >= 3:
            triple = (n-a, n-a+1, n-a+2)
            if read(triple, q) == word[:2]:
                starts.add(triple[0])
        elif a == 1:  # second run has size at least two
            for b in range(2, n):
                triple = (n-1, n-1-b, n-b)
                if read(triple, q) == word[:2]:
                    starts.add(n-1)
        else:
            for b in range(1, n-1):
                triple = (n-2, n-1, n-2-b)
                if read(triple, q) == word[:2]:
                    starts.add(n-2)
    if len(starts) != 1:
        return None
    sequence = [starts.pop()]
    for s in word:
        sequence.append((s - sequence[-1]) % q)
    if set(sequence) != set(range(n)):
        return None
    if any((b-a != 1 and a-b < 2) for a, b in zip(sequence, sequence[1:])):
        return None
    return tuple(sequence)


def collision(q, n):
    if not (q < n and q >= 3):
        raise ValueError
    tail = tuple(range(q + 1, n))
    if len(tail) == 1:
        return tuple(range(n)), (q, q+1) + tuple(range(2, q)) + (0, 1)
    return (tail + tuple(range(q+1)),
            tail + (q,) + tuple(range(1, q)) + (0,))


if __name__ == "__main__":
    for n in range(3, 17):
        all_paths = list(paths(n))
        if n < 9:
            direct = [p for p in permutations(range(n))
                      if all(b-a == 1 or a-b >= 2 for a, b in zip(p, p[1:]))]
            assert set(all_paths) == set(direct)
        for q in range(3, 2 * n, 2):
            if q < n:
                p, r = collision(q, n)
                assert p in all_paths and r in all_paths and p != r
                assert tuple(x % q for x in p) == tuple(x % q for x in r)
                continue
            probe = defaultdict(set)
            for p in all_paths:
                w = read(p, q)
                probe[w[:2]].add(p[0])
                assert blue(w, n, q) == (p == tuple(n-1-x for x in reversed(p)))
                if n <= 10:
                    assert decode(w, n, q) == p
            assert all(len(s) == 1 for s in probe.values())
        if n in (5, 6, 7, 8, 9):
            q = 2*n-3
            counts = Counter(blue(read(p, q), n, q) for p in all_paths)
            print(n, q, "words", len(all_paths), "blue", counts[True],
                  "mirror pairs", counts[False] // 2)
