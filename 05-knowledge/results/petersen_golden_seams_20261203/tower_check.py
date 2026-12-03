"""Exact Petersen tower check from C5 through order 625."""
from collections import deque
from traces_check import compose, identity
from voltage import graph


def lift(base):
    level = {0: 0}
    queue = deque([0])
    tree = set()
    while queue:
        v = queue.popleft()
        for w in sorted(base[v]):
            if w not in level:
                level[w] = level[v] + 1
                tree.add(tuple(sorted((v, w))))
                queue.append(w)
    edges = [(v, w) for v, row in enumerate(base) for w in sorted(row) if v < w]
    chords = [e for e in edges if e not in tree]
    odd = next(e for e in chords if (level[e[0]] - level[e[1]]) % 2 == 0)
    shifted = next((e for e in chords if e != odd), None)
    connections = {}
    lifted = [(5*v+i, 5*v+(i+1)%5) for v in range(len(base)) for i in range(5)]
    for v, w in edges:
        b = int((v, w) == shifted)
        connections[v, w] = (2, b)
        connections[w, v] = (3, -3*b % 5)
        lifted.extend((5*v+i, 5*w+(2*i+b)%5) for i in range(5))
    states = {(0, identity)}
    queue = deque(states)
    while queue:
        v, g = queue.popleft()
        for w in base[v]:
            state = w, compose(connections[v, w], g)
            if state not in states:
                states.add(state)
                queue.append(state)
    return graph(5*len(base), lifted), sum(v == 0 for v, _ in states)


def pentagons(base):
    counts = []
    for v, neighbors in enumerate(base):
        second = set().union(*(base[w] for w in neighbors)) - {v}
        assert not (second & neighbors)
        assert len(second) == sum(len(base[w])-1 for w in neighbors)
        counts.append(sum(len(base[w] & second) for w in second) // 2)
    return counts


def act(adj, vector, shift):
    return [sum(vector[w] for w in row) - shift*vector[v] for v, row in enumerate(adj)]


if __name__ == "__main__":
    base = graph(5, [(i, (i+1)%5) for i in range(5)])
    old = pentagons(base)
    for depth in (1, 2, 3):
        new, group_size = lift(base)
        counts = pentagons(new)
        assert group_size == (4 if depth == 1 else 20)
        assert all(sum(counts[5*v:5*v+5]) == 5*(1+5*len(base[v]))+value
                   for v, value in enumerate(old))
        previous_defect = [8*c - 50*len(base[v]) + 115 for v,c in enumerate(old)]
        defects = [8*c - 50*len(new[v]) + 115 for v,c in enumerate(counts)]
        assert all(d % 2 for d in defects)
        assert previous_defect == [sum(defects[5*v:5*v+5]) for v in range(len(base))]
        assert sum(defects) == 5*23
        if depth == 1:
            assert sorted(defects[:5]) == [3,3,3,3,11]
            high, low = counts.index(12), counts.index(11)
        width = 5 ** (depth-1)
        assert sum(counts[high*width:(high+1)*width]) - sum(counts[low*width:(low+1)*width]) == 1
        size = 5 ** depth
        vector = [1]*size + [-1]*size + [0]*(3*size)
        once = act(new, vector, 2*depth)
        twice = act(new, once, 2*depth)
        assert all(a+b == c for a,b,c in zip(twice, once, vector))
        print("Depth, size, degree, horizontal group, pentagon range:",
              depth, len(new), len(new[0]), group_size, (min(counts), max(counts)))
        base, old = new, counts
