"""Enumerate the thirteen index-nine triangular sublattices and read their clocks."""
from collections import Counter, defaultdict, deque
from itertools import combinations


def quotient(a, b, c):
    """Lattice basis (a,0), (b,c); translations on the torus are twice this."""
    def torus(x, y):
        q, y = divmod(y, 2 * c)
        return (x - q * 2 * b) % (2 * a), y

    def vertex(x, y):
        return min(torus(x, y), torus(-x, -y))

    faces = set()
    for x in range(2 * a):
        for y in range(2 * c):
            left, right = vertex(x + 1, y), vertex(x, y + 1)
            for corner in [vertex(x, y), vertex(x + 1, y + 1)]:
                faces.add(tuple(sorted((left, right, corner))))
    graph = defaultdict(set)
    for face in faces:
        assert len(set(face)) == 3
        for i, j in combinations(face, 2):
            graph[i].add(j)
            graph[j].add(i)
    return faces, graph


def distances(graph, root):
    dist = {root: 0}
    queue = deque([root])
    while queue:
        vertex = queue.popleft()
        for nxt in graph[vertex]:
            if nxt not in dist:
                dist[nxt] = dist[vertex] + 1
                queue.append(nxt)
    return dist


def contains_unit(a, b, c):
    return any(y % c == 0 and (x - (y // c) * b) % a == 0
               for x, y in [(1, 0), (0, 1), (1, -1)])


def main():
    classes = Counter()
    for a, c in [(1, 9), (3, 3), (9, 1)]:
        for b in range(a):
            faces, graph = quotient(a, b, c)
            assert len(graph) == 20 and len(faces) == 36
            degree = {v: len(neighbors) for v, neighbors in graph.items()}
            simple = sum(degree.values()) == 108
            assert simple == (not contains_unit(a, b, c))
            if not simple:
                classes['excluded'] += 1
                continue
            assert Counter(degree.values()) == {3: 4, 6: 16}
            readings = Counter(5 * len(faces) - 7 - sum(degree[v] - 2 for v in face)
                               for face in faces)
            assert readings == {161: 24, 164: 12}
            branch = [v for v in graph if degree[v] == 3]
            rooted = []
            for v in branch:
                d = distances(graph, v)
                rooted.append(tuple(sorted(d[w] for w in branch if w != v)))
            assert len(set(rooted)) == 1
            x, y, z = rooted[0]
            classes[(rooted[0], x ^ y ^ z)] += 1
    assert classes == {'excluded': 3, ((3, 3, 3), 3): 1,
                       ((3, 3, 4), 4): 6, ((2, 5, 5), 2): 3}
    for key, count in classes.items():
        print(f'{key}: {count} sublattices')


if __name__ == '__main__':
    main()
