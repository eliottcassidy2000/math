"""Degree addresses for all orientations of the unlocked Hamilton-chart edges."""
from collections import Counter
from itertools import combinations


def free_edges(n):
    return [(u,v) for u,v in combinations(range(n), 2) if v-u not in (1,n-1)]


def multiplicities(n, blocks):
    free = free_edges(n)
    observations = Counter()
    for word in range(1 << len(free)):
        residual = [0] * n
        observed = 0
        for i,(u,v) in enumerate(free):
            bit = word >> i & 1
            residual[u if bit else v] += 1
            if blocks[u] != blocks[v]:
                observed |= bit << i
        observations[observed,tuple(residual)] += 1
    return Counter(observations.values())


if __name__ == '__main__':
    for n in range(3,7):
        census = multiplicities(n, [i//4 for i in range(n)])
        assert census == {1: 1 << len(free_edges(n))}
        print(n, 'chart completions recovered', census[1])
    assert multiplicities(5, [0]*5) == {1:30, 2:1}
    for n in range(5,14):
        free = set(free_edges(n))
        assert all(sum(edge in free for edge in combinations(five,2)) >= 5
                   for five in combinations(range(n), 5))
