"""Census of marked height-three figurate defects on the two cubic Platonic shelves."""
from collections import Counter, deque
from itertools import combinations

import networkx as nx
import pynauty


def edge_data(faces):
    neighbors = {}
    opposites = {}
    for face in faces:
        for x, y in combinations(face, 2):
            neighbors.setdefault(x, set()).add(y)
            neighbors.setdefault(y, set()).add(x)
            other, = set(face) - {x, y}
            opposites.setdefault((x, y), []).append(other)
    return neighbors, opposites


def census(seed, degree):
    vertices = len(seed)
    # These two seed triangulations have no separating three-cycle.
    seed_faces = frozenset(tuple(sorted(t)) for t in nx.enumerate_all_cliques(seed) if len(t) == 3)
    seen = set()
    queue = deque()
    hist = Counter()

    def insert(faces, distance):
        neighbors, opposites = edge_data(faces)
        graph = pynauty.Graph(vertices, adjacency_dict=neighbors)
        key = pynauty.certificate(graph)
        if key not in seen:
            seen.add(key)
            queue.append((faces, neighbors, opposites, distance))

    insert(seed_faces, 0)
    while queue:
        faces, neighbors, opposites, distance = queue.popleft()
        changes = tuple(sorted(len(row) - degree for row in neighbors.values() if len(row) != degree))
        hist[changes, distance] += 1
        for (x, y), (a, b) in opposites.items():
            if b in neighbors[a]:
                continue
            old = {tuple(sorted((x, y, a))), tuple(sorted((x, y, b)))}
            new = {tuple(sorted((x, a, b))), tuple(sorted((y, a, b)))}
            insert((faces - old) | new, distance + 1)
    return hist


def main():
    for seed, degree in [(nx.octahedral_graph(), 4), (nx.icosahedral_graph(), 5)]:
        hist = census(seed, degree)
        positive = [(changes, dist, count) for (changes, dist), count in hist.items() if changes]
        min_cost = min(sum(i * i for i in changes) for changes, _, _ in positive)
        min_support = min(len(changes) for changes, _, _ in positive)
        print('faces',len(seed),'types',sum(hist.values()),'minimum sum of squares',min_cost,
              'fewest incorrect marked reports',min_support)
        print('nearest in squared cost', sorted((changes, dist, count) for changes, dist, count
                                                in positive if sum(i*i for i in changes) == min_cost))
        print('fewest errors', sorted((changes, dist, count) for changes, dist, count
                                     in positive if len(changes) == min_support))


if __name__ == '__main__':
    main()
