"""Independent fixed circuit toggles on simple square-sum paths, with gains of two edges."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import factorial, isqrt


class SquareSum:
    def __init__(self, order):
        self.vertices = range(1, order + 1)
        self.neighbors = {i: [] for i in self.vertices}
        self.edges = []
        for u, v in combinations(self.vertices, 2):
            root = isqrt(u + v)
            if root**2 == u + v:
                bit = 1 << len(self.edges)
                self.edges.append((u, v))
                self.neighbors[u].append((v, bit))
                self.neighbors[v].append((u, bit))
        self.signatures = self.circuits()

    def circuits(self):
        signatures = {}

        def visit(path_start, first_neighbor, current, used, word, signature):
            for v, bit in self.neighbors[current]:
                root = isqrt(v + current)
                new_signature = signature ^ (1 << root)
                if v == path_start and current > first_neighbor:
                    signatures[word ^ bit] = new_signature & 124  # retain roots 2,...,6
                if v > path_start and not used >> v & 1:
                    visit(path_start, first_neighbor, v, used | 1 << v, word | bit, new_signature)

        for u in self.vertices:
            for v, bit in self.neighbors[u]:
                if v > u:
                    visit(u, v, v, (1 << u) | (1 << v), bit, 1 << isqrt(u + v))
        return signatures

    def paths_from(self, u, finish):
        ends = defaultdict(list)

        def extend(current, used, word):
            ends[current].append(word)
            if current == finish:
                return
            for v, bit in self.neighbors[current]:
                if not used >> v & 1:
                    extend(v, used | 1 << v, word | bit)

        extend(u, 1 << u, 0)
        return ends

    @lru_cache(maxsize=None)
    def support(self, word):
        if not word:
            return 0
        bit = word & -word
        u, v = self.edges[bit.bit_length() - 1]
        return self.support(word ^ bit) | 1 << u | 1 << v

    def detour(self, path, circuit):
        edges = (path & circuit).bit_count()
        vertices = (self.support(path) & self.support(circuit)).bit_count()
        return edges > 0 and vertices == edges + 1

    def path_cubes(self, paths, physical):
        by_length = defaultdict(set)
        for p in paths:
            by_length[p.bit_count()].add(p)

        def allowed(p, cycle):
            return not physical or self.detour(p, cycle)

        for p in paths:
            length = p.bit_count()
            directions = []
            for q in by_length[length + 2]:
                cycle = p ^ q
                signature = self.signatures.get(cycle, 0)
                if signature and allowed(p, cycle):
                    directions.append((cycle, signature))
            triangles = []
            for i, (a, sa) in enumerate(directions):
                adjacent = set()
                for j, (b, sb) in enumerate(directions[:i]):
                    if sa != sb and p ^ a ^ b in by_length[length + 4]:
                        if allowed(p ^ a, b) and allowed(p ^ b, a):
                            adjacent.add(j)
                for j in adjacent:
                    b, sb = directions[j]
                    for k in adjacent & triangles[j]:
                        c, sc = directions[k]
                        if sa ^ sb ^ sc == 0 or p ^ a ^ b ^ c not in by_length[length + 6]:
                            continue
                        if allowed(p ^ a ^ b, c) and allowed(p ^ a ^ c, b) and allowed(p ^ b ^ c, a):
                            yield p, (a, b, c)
                triangles.append(adjacent)

    def cubes(self, endpoints=None, physical=True):
        starts = self.vertices if endpoints is None else [endpoints[0]]
        finish = None if endpoints is None else endpoints[1]
        for u in starts:
            ends = self.paths_from(u, finish)
            for v, paths in ends.items():
                if v > u and (finish is None or v == finish):
                    yield from self.path_cubes(paths, physical)


def independent_packings(graph, share_vertices=False):
    """Count disjoint triples and count the independent ones by their circuit lengths."""
    cycles = list(graph.signatures.items())
    supports = [cycle if share_vertices else graph.support(cycle) for cycle, _ in cycles]
    all_triples = 0
    independent = Counter()
    previous = []
    for i, (a, sa) in enumerate(cycles):
        disjoint = {j for j in range(i) if not supports[i] & supports[j]}
        for j in disjoint:
            b, sb = cycles[j]
            for k in disjoint & previous[j]:
                c, sc = cycles[k]
                all_triples += 1
                if sa and sb and sc and len({sa, sb, sc}) == 3 and sa ^ sb ^ sc:
                    independent[tuple(sorted(z.bit_count() for z in (a, b, c)))] += 1
        previous.append(disjoint)
    return all_triples, independent


def check_weights():
    graph = SquareSum(24)
    edge_bits = {edge: 1 << i for i, edge in enumerate(graph.edges)}

    def word(seq):
        return sum(edge_bits[tuple(sorted((u, v)))] for u, v in zip(seq, seq[1:]))

    base = word((7, 9, 16, 20, 5, 4, 12, 24, 1, 8, 17, 19))
    circuits = [(1, 3, 13, 12, 24), (1, 8, 17, 19, 6, 10, 15), (2, 7, 9, 16, 20, 5, 11, 14)]
    toggles = [word(c + c[:1]) for c in circuits]
    paths = set(graph.paths_from(7, 19)[19])
    for k in (0, 1, ((1 << 60) * ((1 << 61) - 1) - 16) // 6):
        weights = (1, 2 + k, 2, 1 + k, 1)
        for mask in range(8):
            corner = base
            for i, c in enumerate(toggles):
                if mask >> i & 1:
                    corner ^= c
            assert corner in paths and all(graph.detour(corner, c) for c in toggles)
            total = sum(weights[isqrt(u + v) - 2] for i, (u, v) in enumerate(graph.edges) if corner >> i & 1)
            assert total == 15 + 6*k + 2*mask.bit_count()


if __name__ == "__main__":
    midpoint = (1 << 60) * ((1 << 61) - 1)
    assert 5**52 < midpoint - 1 < midpoint + 1 < 9 * 5**51
    assert factorial(38)**10 * factorial(19)**380 * factorial(20)**361 < (midpoint - 1)**380
    for r in range(2, 38):
        assert factorial(r)**(2*(r*r-1)) >= factorial(r-1)**(r*(r+1)) * factorial(r+1)**(r*(r-1))
    check_weights()
    print("weighted cube including exponent 61: verified")
    for n, v_counts, e_counts in (
        (23, (0, 0), {}), (24, (0, 0), {(5, 7, 8): 1}),
        (25, (1, 0), {(5, 7, 8): 1}), (26, (3, 1), {(5, 7, 8): 1, (6, 8, 8): 2}),
    ):
        graph = SquareSum(n)
        total, independent = independent_packings(graph)
        assert (total, sum(independent.values())) == v_counts
        assert independent_packings(graph, share_vertices=True)[1] == e_counts
        print("circuit packings", n, v_counts, e_counts)

    for n, physical, exists in ((24, False, False), (25, False, True),
                                (25, True, False), (26, True, True)):
        graph = SquareSum(n)
        assert (next(graph.cubes(physical=physical), None) is not None) == exists
        print("any endpoints", n, "physical" if physical else "relaxed", exists)

    ends = (14, 15)
    assert next(SquareSum(32).cubes(ends), None) is None
    graph = SquareSum(33)
    by_length, by_overlap = Counter(), Counter()
    edge_33 = 1 << graph.edges.index((31, 33))
    for p, toggles in graph.cubes(ends):
        by_length[p.bit_count()] += 1
        vertex_disjoint = all(not graph.support(a) & graph.support(b) for a, b in combinations(toggles, 2))
        edge_disjoint = all(not a & b for a, b in combinations(toggles, 2))
        by_overlap[vertex_disjoint, edge_disjoint] += 1
        assert any(c & edge_33 for c in toggles)
    assert by_length == {11: 5, 12: 9, 13: 9, 14: 13, 15: 18, 16: 6, 17: 2}
    assert sum(by_overlap.values()) == 62 and by_overlap[True, True] == 42
    print("fixed 14 and 15, first exact cubes at 33:", sorted(by_length.items()))
    print("vertex-disjoint and edge-disjoint:", by_overlap)
