"""Fixed prime examples and exhaustive binary cut codes. Python 3.10+."""
from itertools import combinations, product
from collections import Counter


def edges(n):
    if n == 5:
        return list(combinations(range(n), 2))
    pairs = list(combinations(range(5), 2))
    graph = [(i, j) for i, j in combinations(range(10), 2)
             if set(pairs[i]).isdisjoint(pairs[j])]
    if n == 11:
        graph.remove((0, 7))
        graph.extend([(0, 10), (7, 10), (1, 10)])
    return graph


def encode(bits, graph):
    return sum((((bits >> i) ^ (bits >> j)) & 1) << h
               for h, (i, j) in enumerate(graph))


def report(u, v, w, m):
    return u * pow(v, 5, m) * pow(w, 5, m) % m


def comparisons(labels, graph):
    ans = []
    for i, j in graph:
        k = next(k for k in range(len(labels)) if k not in (i, j))
        x, y, z = labels[i], labels[j], labels[k]
        r, s = report(x, y, z, 32), report(y, x, z, 32)
        assert report(x, y, z, 40) == x*y*z % 40
        ans.append(r * pow(s, -1, 32) % 32)
    return ans


def test(a, b, n):
    assert all(x % 4 == y % 4 for x, y in zip(a, b))
    graph = edges(n)
    words = [encode(i, graph) for i in range(0, 1 << n, 2)]
    distance = min(w.bit_count() for w in words[1:])
    assert distance == (4 if n == 5 else 3)
    # Single-error decoding spheres, including the no-error word.
    covered = {w ^ e for w in words for e in [0] + [1 << j for j in range(len(graph))]}
    assert len(covered) == len(words)*(1+len(graph))
    delta = sum((((a[i]-b[i])//4) % 2) << i for i in range(n))
    r, s = comparisons(a[:n], graph), comparisons(b[:n], graph)
    changes = sum((u != v) << h for h, (u, v) in enumerate(zip(r, s)))
    assert changes == encode(delta, graph)
    print(n, len(graph), distance, ''.join(str((delta >> i) & 1) for i in range(n)),
          changes.bit_count())


def lists(q):
    # Quotient received words by a spanning tree. The six chord syndromes
    # classify cosets. Count errors of weight at most two in each coset.
    graph = edges(10)
    parent = {0}
    tree = []
    for _ in range(9):
        i = next(i for i, (a, b) in enumerate(graph) if (a in parent) != (b in parent))
        parent.update(graph[i])
        tree.append(i)
    counts = Counter()
    for d in range(3):
        for indices in combinations(range(15), d):
            for values in product(range(1, q), repeat=d):
                e = dict(zip(indices, values))
                t = {0: 0}
                for i in tree:
                    a, b = graph[i]
                    if a in t:
                        t[b] = t[a] + e.get(i, 0)
                    else:
                        t[a] = t[b] - e.get(i, 0)
                key = tuple((e.get(i, 0)+t[a]-t[b]) % q
                            for i, (a, b) in enumerate(graph) if i not in tree)
                counts[key] += 1
    hist = Counter(counts.values())
    assert max(hist) == 3 and hist[3] == (15+10*(q-2))*(q-1) and hist[2] == 30*(q-1)
    print("alphabet", q, "cosets by positive list size", sorted(hist.items()))


if __name__ == "__main__":
    for q in (2, 4, 8, 16, 32):
        lists(q)
    for m in range(4, 16):
        for phase in (1, 3):
            fourths = {pow(x, 4, 1 << m) for x in range(phase, 1 << (m-2), 4)}
            assert fourths == set(range(1, 1 << m, 16))
    test([316424683, 316424687, 316424737, 316424809, 316424833],
         [164899223, 164899247, 164899297, 164899369, 164899373], 5)
    a = [416284391, 416284409, 416284441, 416284459, 416284469, 416284481,
         416284483, 416284487, 416284489, 416284493, 416284507]
    b = [634686743, 634686749, 634686757, 634686763, 634686781, 634686797,
         634686799, 634686803, 634686809, 634686841, 634686859]
    for n in (10, 11):
        test(a, b, n)

