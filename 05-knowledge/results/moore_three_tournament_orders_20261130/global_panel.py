"""Construct and audit a partial degree-57 graph with a Hoffman–Singleton transversal."""
from collections import Counter
from itertools import combinations
from pathlib import Path

from panel import SIZE, build_cubic_panel


HERE = Path(__file__).resolve().parent
PACKETS = 5
WIDTH = 10
ADDRESSES = PACKETS * WIDTH
SEED = (2, 30, 50, 48, 50, 32, 52, 63, 51, 3)
PAIRS = tuple(combinations(range(5), 2))


def rows(name):
    for line in (HERE / name).read_text().splitlines():
        if line and not line.startswith('#'):
            yield tuple(map(int, line.split()))


def seed_site(address):
    return SIZE * address + SEED[address % WIDTH]


def cyclic_pair(x, step):
    return PAIRS.index(tuple(sorted(((x - step) % 5, (x + step) % 5))))


def seed_channels():
    channels = set()
    for g in range(PACKETS):
        for h in range(PACKETS):
            if g == h:
                continue
            for x in range(5):
                i = WIDTH * g + cyclic_pair(x, 1)
                j = WIDTH * h + cyclic_pair(x + 2 * (g - h) ** 2, 2)
                channels.add(tuple(sorted((i, j))))
    assert len(channels) == 100
    return channels


def build_global():
    packet = build_cubic_panel()
    graph = []
    for g in range(PACKETS):
        offset = g * len(packet)
        graph.extend({v + offset for v in neighbors} for neighbors in packet)
    channels = set()

    def add_matching(i, j, images):
        assert 0 <= i < j < ADDRESSES and i // WIDTH != j // WIDTH
        assert (i, j) not in channels and sorted(images) == list(range(SIZE))
        channels.add((i, j))
        for x, y in enumerate(images):
            u, v = i * SIZE + x, j * SIZE + y
            graph[u].add(v)
            graph[v].add(u)

    for i, j, slope, offset in rows('seed_matchings.txt'):
        images = [(slope * x + offset) % SIZE for x in range(SIZE)]
        assert images[SEED[i % WIDTH]] == SEED[j % WIDTH]
        add_matching(i, j, images)
    assert channels == seed_channels()
    for i, j, *images in rows('extra_matchings.txt'):
        assert images[SEED[i % WIDTH]] != SEED[j % WIDTH]
        add_matching(i, j, images)
    assert len(channels) == 206
    return graph


def check_seed(graph):
    seed = tuple(map(seed_site, range(ADDRESSES)))
    adjacency = [{j for j in range(ADDRESSES) if seed[j] in graph[v]} for v in seed]
    assert all(len(neighbors) == 7 for neighbors in adjacency)
    assert all(int(j in adjacency[i]) + len(adjacency[i] & adjacency[j]) == 1
               for i, j in combinations(range(ADDRESSES), 2))
    expected = seed_channels()
    for i, j in combinations(range(ADDRESSES), 2):
        if i // WIDTH == j // WIDTH:
            actual_pair = set(PAIRS[i % WIDTH]).isdisjoint(PAIRS[j % WIDTH])
        else:
            actual_pair = (i, j) in expected
        assert (j in adjacency[i]) == actual_pair
    print('50 transversal vertices, 175 induced edges; degree 7, lambda 0, mu 1')


def check_quota(graph):
    for u, neighbors in enumerate(graph):
        i = u // SIZE
        used = Counter(v // SIZE for v in neighbors)
        assert u not in neighbors and all(u in graph[v] for v in neighbors)
        for j in range(ADDRESSES):
            if i == j:
                bound = 2
            elif i // WIDTH != j // WIDTH:
                bound = 1
            elif set(PAIRS[i % WIDTH]).isdisjoint(PAIRS[j % WIDTH]):
                bound = 5
            else:
                bound = 0
            assert used[j] <= bound
        # No repetition among the distance-zero, distance-one, and
        # nonbacktracking distance-two endpoints from this particular root.
        reached = neighbors | {u}
        for v in neighbors:
            second = graph[v] - {u}
            assert reached.isdisjoint(second)
            reached.update(second)


def distance_profile(graph):
    # Each round forms all balls of radius r+1 from those of radius r.
    n = len(graph)
    balls = [1 << i for i in range(n)]
    ordered_pairs = n
    distance = 0
    histogram = {}
    while ordered_pairs < n * n:
        expanded = balls.copy()
        for i, neighbors in enumerate(graph):
            for j in neighbors:
                expanded[i] |= balls[j]
        new_count = sum(ball.bit_count() for ball in expanded)
        assert new_count > ordered_pairs, 'graph is disconnected'
        distance += 1
        histogram[distance] = (new_count - ordered_pairs) // 2
        balls, ordered_pairs = expanded, new_count
    return distance, histogram


def main():
    graph = build_global()
    assert len(graph) == 3250
    degrees = Counter(map(len, graph))
    assert sum(deg * n for deg, n in degrees.items()) == 2 * 39065
    check_seed(graph)
    check_quota(graph)
    print('3250 sites, 39065 edges, degrees', dict(sorted(degrees.items())))
    diameter, pairs = distance_profile(graph)
    print('diameter', diameter, 'unordered pairs by distance', pairs)


if __name__ == '__main__':
    main()
