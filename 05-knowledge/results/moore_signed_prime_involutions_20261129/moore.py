"""Pentagon returns in diameter-two Moore graphs. No external packages."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def edge(i, j):
    return tuple(sorted((i, j)))


def graph(n, edges):
    neighbours = [set() for _ in range(n)]
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
    return neighbours


def petersen():
    labels = list(combinations(range(5), 2))
    return graph(10, ((i, j) for i, j in combinations(range(10), 2)
                      if not set(labels[i]).intersection(labels[j])))


def hoffman_singleton():
    # Five pentagons, five pentagrams, and an affine matching between each pair.
    edges = []
    for i in range(5):
        for j in range(5):
            edges.append((5*i + j, 5*i + (j+1) % 5))
            edges.append((25 + 5*i + j, 25 + 5*i + (j+2) % 5))
            for k in range(5):
                edges.append((5*i + j, 25 + 5*k + (j+i*k) % 5))
    return graph(50, edges)


def cycle_edges(word):
    return frozenset(edge(i, j) for i, j in zip(word, word[1:] + word[:1]))


def simple_pentagons(g):
    found = set()
    def extend(start, path):
        if len(path) == 5:
            if start in g[path[-1]]:
                found.add(cycle_edges(path))
            return
        for v in g[path[-1]]:
            if v > start and v not in path:
                extend(start, path + [v])
    for root in range(len(g)):
        extend(root, [root])
    return found


def rooted_basis(g, root, edges):
    parent = {leaf: branch for branch in g[root] for leaf in g[branch] - {root}}
    tree = {edge(root, branch) for branch in g[root]}
    tree.update(edge(v, p) for v, p in parent.items())
    return {e: cycle_edges([root, parent[e[0]], e[0], e[1], parent[e[1]]])
            for e in edges - tree}


def reduced_count(g, n):
    """Oriented cyclically non-backtracking walks with a marked starting step."""
    def extend(start, second, previous, current, left):
        if left == 0:
            return int(start in g[current] and previous != start and second != current)
        return sum(extend(start, second, current, v, left-1)
                   for v in g[current] if v != previous)
    return sum(extend(u, v, u, v, n-2) for u, hood in enumerate(g) for v in hood)


def two_cover(g, exchange):
    edges = []
    for u, hood in enumerate(g):
        for v in hood:
            if u < v:
                shift = int((u, v) in exchange)
                edges += [(2*u+s, 2*v+(s ^ shift)) for s in (0, 1)]
    return graph(2*len(g), edges)


def verify_base(g, d):
    n = d*d + 1
    require(len(g) == n and all(len(hood) == d for hood in g), "wrong profile")
    edges = {edge(i, j) for i, hood in enumerate(g) for j in hood}
    for i, j in combinations(range(n), 2):
        require(len(g[i] & g[j]) == int(j not in g[i]), "common-neighbor count")
    cycles = sorted(simple_pentagons(g), key=lambda c: sorted(c))
    incidence = {e: 0 for e in edges}
    for i, c in enumerate(cycles):
        for e in c:
            incidence[e] |= 1 << i
    k = (d-1)**2
    require(all(s.bit_count() == k for s in incidence.values()), "single incidence")
    for e, f in combinations(edges, 2):
        pairs = (incidence[e] & incidence[f]).bit_count()
        if set(e) & set(f):
            require(pairs == d-1, "wedge incidence")
        else:
            require(pairs <= 1, "disjoint incidence")
    for root in range(n):
        basis = rooted_basis(g, root, edges)
        actual = {c for c in cycles if any(root in e for e in c)}
        require(set(basis.values()) == actual and len(basis) == len(edges)-n+1, "basis")
    print(f"degree {d}: {len(cycles)} pentagons; rooted basis of size {len(basis)}")
    return edges, cycles, incidence


def main():
    five = graph(5, ((i, (i+1) % 5) for i in range(5)))
    verify_base(five, 2)
    g = petersen()
    edges, cycles, col = verify_base(g, 3)
    basis = list(sorted(rooted_basis(g, 0, edges)))
    histogram = Counter()
    for mask in range(1 << len(basis)):
        changed = {e for i, e in enumerate(basis) if mask >> i & 1}
        w = sum(len(c & changed) % 2 for c in cycles)
        histogram[w] += 1
        signing = edges - changed
        for length in range(1, 6):
            # Ordinary signed adjacency traces independently give the closed-walk moments.
            trace = 0
            for start in range(len(g)):
                counts = [int(u == start) for u in range(len(g))]
                for _ in range(length):
                    counts = [sum((-1 if edge(u,v) in signing else 1)*counts[v]
                                  for v in hood) for u, hood in enumerate(g)]
                trace += counts[start]
            expected = (0, 30, 0, 150, 10*(2*w-len(cycles)))[length-1]
            require(trace == expected, "signed adjacency moment")
        cover = two_cover(g, signing)
        require(reduced_count(cover, 5) == 20*w, "oriented marked pentagon lifts")
    require(histogram[0] == histogram[len(cycles)] == 1, "two exceptional classes")
    require(sum(w*a for w, a in histogram.items()) == 32*len(cycles), "mean")
    require(sum((2*w - len(cycles))**2*a for w, a in histogram.items())
            == 64*len(cycles), "variance")
    print(f"Petersen: all 64 cover classes, pentagon histogram {dict(sorted(histogram.items()))}")
    require(reduced_count(g, 11) == 2640, "odd primitive walk census")
    require(reduced_count(g, 9) == 360, "length-nine census")
    verify_base(hoffman_singleton(), 7)
    n, d = 3250, 57
    k = (d-1)**2
    upper = 2*k
    max_support = 5*upper // n
    require(max_support == 9 and all(s*k - 2*comb(s, 2)*(d-1) > upper
            for s in range(3, max_support+1)), "degree-57 cut bound")
    weights = (k, 2*(k-(d-1)), 2*(k-1), 2*k)
    require(weights == (3136, 6160, 6270, 6272), "two-edge weights")
    e = n*d//2
    n5 = n*(e-n+1)//5
    pairs = (e, n*comb(d, 2), 5*n5, comb(e, 2)-n*comb(d, 2)-5*n5)
    require(pairs == (92625, 5187000, 290472000, 3993990000), "class multiplicities")
    # Spectral support [-2,2] in normalized coordinates. All rounding is integer.
    q = d-1
    m = Fraction(d, q)
    bound = 2*m*(3-m)/(4-m)
    delta2 = (n*bound/10)**2 * q**5
    delta = isqrt(delta2.numerator // delta2.denominator)
    # The total pentagon count is divisible by four, and w is even.
    require(n5 % 4 == 0 and k % 2 == 0, "parity for endpoints")
    delta -= delta % 4
    window = ((n5-delta)//2, (n5+delta)//2)
    require(window == (23887236, 34207164), "Ramanujan window")
    print(f"degree 57 (conditional): low return weights {weights}, multiplicities {pairs}")
    print(f"connected non-bipartite Ramanujan cover requires pentagon weight in {window}")


if __name__ == "__main__":
    main()
