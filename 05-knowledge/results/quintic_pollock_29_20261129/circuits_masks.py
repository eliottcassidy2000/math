"""Exact square-sum signature censuses. Run with Python 3.10 or later."""
import argparse
from collections import Counter, defaultdict
from math import isqrt


def graph(n):
    """Zero-based internal labels and the bit for each arc's square root."""
    neighbors = [[] for _ in range(n)]
    bits = [{} for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            root = isqrt(i + j + 2)
            if root * root == i + j + 2:
                neighbors[i].append(j)
                neighbors[j].append(i)
                bits[i][j] = bits[j][i] = 1 << (root - 2)
    return neighbors, bits


def necklaces(n, path_mode=False):
    """Count Hamilton cycles up to rotation/reversal, refining by the ports of n."""
    neighbors, bits = graph(n)
    if path_mode:
        # Deleting a neutral extra site from a necklace gives a path and its two ports.
        for i in range(n):
            neighbors[i].append(n)
            bits[i][n] = 0
        neighbors.append(list(range(n)))
        bits.append(dict.fromkeys(range(n), 0))
        n += 1
    adj = [sum(1 << j for j in row) for row in neighbors]
    full = (1 << n) - 1
    root = min(range(n), key=lambda i: len(neighbors[i]))
    path = [root]
    by_ports = defaultdict(Counter)

    def visit(v, todo, mask):
        if not todo:
            if root in bits[v] and path[1] < v:
                k = path.index(n - 1)
                ends = tuple(sorted((path[k-1] + 1, path[(k+1) % n] + 1)))
                by_ports[ends][mask ^ bits[v][root]] += 1
            return
        choices = adj[v] & todo
        if not choices:
            return
        active = todo | (1 << root) | (1 << v)
        forced = 0
        remaining = todo
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            degree = (adj[bit.bit_length()-1] & active).bit_count()
            if degree < 2:
                return
            if degree == 2:
                forced |= choices & bit
        if forced:
            if forced & (forced - 1):
                return
            choices = forced
        while choices:
            bit = choices & -choices
            choices ^= bit
            u = bit.bit_length() - 1
            path.append(u)
            visit(u, todo ^ bit, mask ^ bits[v][u])
            path.pop()

    for u in neighbors[root]:
        path.append(u)
        visit(u, full ^ (1 << root) ^ (1 << u), bits[root][u])
        path.pop()
    return dict(by_ports)


def hexagons(n, largest_start=None):
    neighbors, bits = graph(n)
    def extend(path, mask):
        v = path[-1]
        if len(path) == 6:
            if path[0] in bits[v] and path[1] < v:
                yield tuple(x+1 for x in path), mask ^ bits[v][path[0]]
            return
        for u in neighbors[v]:
            if u > path[0] and u not in path:
                yield from extend(path + [u], mask ^ bits[v][u])
    for i in range(n if largest_start is None else min(n, largest_start)):
        yield from extend([i], 0)


def fold(mask, residue):
    return sum((mask >> i) & 1 for i in range(mask.bit_length())
               if (i + 2) % 4 == residue) % 2


def reflect(word, heights, start):
    vertices = [start]
    for k in word:
        vertices.append(heights(k) - vertices[-1])
    return vertices


def main():
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument('--fixed-ports', action='store_true',
                         help='extend the slower open-path census through size 41')
    args = options.parse_args()
    expected = [(0,0,0)]*3 + [(1,1,1),(1,1,1),(11,7,7),(57,16,16),
        (31,12,12),(20,13,13),(25,8,8),(50,14,14),(64,21,21),
        (464,54,32),(1062,62,32),(4337,64,32)]
    for n, target in enumerate(expected, 29):
        ports = necklaces(n)
        counts = sum(ports.values(), Counter())
        reads = {z & 31 for z in counts}
        result = sum(counts.values()), len(counts), len(reads)
        assert result == target
        print('necklaces, full signatures, inherited rules:', n, *result)
        if n == 41:
            project = {p: {z & 31 for z in c} for p, c in ports.items()}
            for p, c in sorted(ports.items()):
                exclusive = project[p] - set.union(*(s for h,s in project.items() if h != p))
                print('ports',p,'counts',sum(c.values()),len(c),'exclusive',sorted(exclusive))
            assert project[8,23] | project[8,40] == set(range(32))
    for n in range(3, 42 if args.fixed_ports else 35):
        ports = necklaces(n, path_mode=True)
        by_start = defaultdict(set)
        for (a, b), rows in ports.items():
            projected = {z & 31 for z in rows}
            by_start[a].update(projected)
            by_start[b].update(projected)
        all_rules = set().union(*by_start.values())
        roots = sorted(a for a, values in by_start.items() if len(values) == 32)
        assert (len(all_rules) == 32) == (n >= 31)
        if n <= 34:
            assert bool(roots) == (n == 34)
        universal_pairs = [p for p, rows in ports.items() if len({z & 31 for z in rows}) == 32]
        assert len(universal_pairs) == (235 if n == 41 else 0)
        if n >= 29:
            print('paths, projected rules, best start, universal starts, universal pairs:',
                  n, sum(sum(c.values()) for c in ports.values()), len(all_rules),
                  max(map(len, by_start.values())), roots, len(universal_pairs))
    exceptional = [(max(path), path, mask) for path, mask in hexagons(52) if fold(mask, 1)]
    assert min(exceptional) == (52, (1,3,13,12,52,48), 365)
    print('first cross-class hexagon:', min(exceptional))
    # Each nonzero projected mask uses an edge whose endpoint sum is at most 36.
    # For weight four or five, the proved all-order bound is Q_289.
    first = {}
    for path, z in hexagons(289, largest_start=35):
        m = z & 31
        first[m] = min(max(path), first.get(m, 290))
    assert set(range(32)) - set(first) == {15, 27, 30, 31}
    assert max(first.values()) == first[7] == 181
    print('projected hexagon first sizes:', [first.get(i) for i in range(32)])
    def circulant_class(mask):
        orbit = []
        for _ in range(5):
            orbit.extend((mask, 31 ^ mask))
            mask = sum(((mask >> (d-1)) & 1) << (min((3*d) % 11, (-3*d) % 11)-1)
                       for d in range(1, 6))
        return min(orbit)
    debut = {c: min((order, mask) for mask, order in first.items() if circulant_class(mask) == c)
             for c in {circulant_class(m) for m in range(32)}}
    assert debut == {0:(23,0), 1:(25,2), 3:(19,17), 5:(52,13)}
    print('circulant class first hexagons:', debut)
    quintic_abscissas = sorted((n,m) for m,n in first.items() if circulant_class(m) == 5)
    assert quintic_abscissas == [(52,13),(61,9),(61,24),(66,22),(73,18),
                                (78,5),(81,26),(85,6),(134,25),(181,7)]
    print('first hexagons for all ten order-25 abscissas', quintic_abscissas)
    for k in range(6, 102):
        word = (k,k-1,k-3,k-4,k-3,k-1)
        n = k*k//2+1
        v = reflect(word, lambda j: j*j, n)
        assert v[-1] == n and len(set(v[:-1])) == 6 and min(v)>0 and max(v)==n
        tetra = lambda j: j*(j+1)*(j+2)//6
        u = tetra(k)//3
        path = reflect(word, tetra, u)
        assert path[-1] == u-2
    print('reflection templates checked through root 101')


if __name__ == '__main__':
    main()
