"""Check the order-averaged path polynomial directly for every graph on four vertices and C5."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, combinations
from math import factorial, comb


def check(n, edges):
    words = list(permutations(range(n)))
    def edge(a, b):
        return tuple(sorted((a, b))) in edges
    def adjacent(word):
        return [edge(a, b) for a, b in zip(word, word[1:])]
    def descent(rank_word):
        return tuple(i for i in range(n-1) if rank_word[i] > rank_word[i+1])
    descents = Counter(map(descent, words))
    graph_counts = Counter()
    predictions = Counter()
    observed = Counter()
    for word in words:
        pattern = adjacent(word)
        count = sum(pattern)
        graph_counts[count] += 1
        predictions[count] += descents[tuple(i for i in range(n-1) if pattern[i])]
        for ranks in words:
            if all((ranks[a] > ranks[b]) == e for (a, b), e in zip(zip(word, word[1:]), pattern)):
                observed[count] += 1
    assert predictions == observed
    assert set(graph_counts) == set(range(min(graph_counts), max(graph_counts)+1))
    expansions = Counter()
    for k in range(len(edges)+1):
        for subset in combinations(edges, k):
            nbr = [set() for _ in range(n)]
            for a, b in subset:
                nbr[a].add(b)
                nbr[b].add(a)
            if any(len(v)>2 for v in nbr):
                continue
            seen = set()
            components = 0
            for i in range(n):
                if len(nbr[i]) == 1 and i not in seen:
                    components += 1
                    stack = [i]
                    while stack:
                        x = stack.pop()
                        if x not in seen:
                            seen.add(x)
                            stack.extend(nbr[x]-seen)
            if any(nbr[i] and i not in seen for i in range(n)):
                continue
            expansions[k] += 2**components * factorial(n-k)
    for k in range(n):
        assert sum(v*comb(x, k) for x, v in graph_counts.items() if x>=k) == expansions[k]
    degrees = {sum(i in e for e in edges) for i in range(n)}
    if len(degrees) == 1:
        d, = degrees
        mean = Fraction(sum(x*v for x, v in graph_counts.items()), factorial(n))
        var = sum((x-mean)**2*v for x, v in graph_counts.items())/factorial(n)
        assert (mean, var) == (d, d-Fraction(d*d, n-1))
    return graph_counts


if __name__ == "__main__":
    pairs = list(combinations(range(4), 2))
    for mask in range(64):
        check(4, {p for i, p in enumerate(pairs) if mask >> i & 1})
    cycle = {tuple(sorted((i, (i+1) % 5))) for i in range(5)}
    print("all graphs on four vertices; C5 adjacency counts", sorted(check(5, cycle).items()))
