"""Exact square-slope and affine transport checks. Uses only Python's standard library."""

from collections import Counter, deque
import json
from pathlib import Path
from itertools import combinations, product
from math import gcd
from heapq import heapify, heappop, heappush


def graph(n, edges):
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert x != y
        adj[x].add(y)
        adj[y].add(x)
    return adj


def squares(adj):
    for x, row in enumerate(adj):
        for y in range(x + 1, len(adj)):
            for a, b in combinations(sorted(row & adj[y]), 2):
                if x < a:
                    yield (x, a, y, b)


def slope_test(adj, exponents=None, modulus=4):
    """Eliminate over F2, retaining actual square witnesses for contradictions."""
    edges = [(x, y) for x, row in enumerate(adj) for y in sorted(row) if x < y]
    index = {e: i for i, e in enumerate(edges)}
    if exponents is None:
        exponents = [1]*len(edges)
    faces = list(squares(adj))
    def obstruction(face):
        signed = sum((1 if u < v else -1) * exponents[index[min(u,v),max(u,v)]]
                     for u, v in zip(face, face[1:] + face[:1]))
        assert signed % (modulus//2) == 0
        return signed // (modulus//2) % 2

    basis = {}
    first = None
    for number, face in enumerate(faces):
        variables, rhs = 0, obstruction(face)
        for u, v in zip(face, face[1:] + face[:1]):
            variables ^= 1 << index[min(u, v), max(u, v)]
        labels = 1 << number
        while variables:
            pivot = variables.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = variables, rhs, labels
                break
            v0, b0, l0 = basis[pivot]
            variables, rhs, labels = variables ^ v0, rhs ^ b0, labels ^ l0
        if not variables and rhs and first is None:
            first = [f for j, f in enumerate(faces) if (labels >> j) & 1]
    if first:
        counts = Counter()
        for f in first:
            for a, b in zip(f, f[1:] + f[:1]):
                counts[tuple(sorted((a, b)))] += 1
        assert all(v % 2 == 0 for v in counts.values()) and sum(map(obstruction, first)) % 2
    return len(faces), len(basis), first



def integral_homology(adj):
    """Contract a tree, eliminate unit coefficients over Z, report the last relation gcd."""
    tree = set()
    seen, bfs = {0}, [0]
    for u in bfs:
        for v in sorted(adj[u] - seen):
            tree.add(tuple(sorted((u, v))))
            seen.add(v)
            bfs.append(v)
    edges = [(u, v) for u, row in enumerate(adj) for v in sorted(row)
             if u < v and (u, v) not in tree]
    index = {e: i for i, e in enumerate(edges)}
    rows = []
    occurrences = [set() for _ in edges]
    queue = []
    for i, face in enumerate(squares(adj)):
        row = {}
        for a, b in zip(face, face[1:] + face[:1]):
            edge = tuple(sorted((a, b)))
            if edge in index:
                j = index[edge]
                row[j] = 1 if a < b else -1
                occurrences[j].add(i)
        rows.append(row)
        if row:
            queue.append((len(row), i))
    heapify(queue)
    live = set(range(len(edges)))
    while queue:
        size, i = heappop(queue)
        pivot_row = rows[i]
        if len(pivot_row) != size:
            continue
        pivot = min((j for j, v in pivot_row.items() if abs(v) == 1),
                    default=None, key=lambda j: (len(occurrences[j]), j))
        if pivot is None:
            continue
        live.remove(pivot)
        for h in list(occurrences[pivot] - {i}):
            row = rows[h]
            multiplier = row[pivot] * pivot_row[pivot]
            for j, value in pivot_row.items():
                if j not in row:
                    occurrences[j].add(h)
                row[j] = row.get(j, 0) - multiplier*value
                if not row[j]:
                    del row[j]
                    occurrences[j].remove(h)
            if row and any(abs(v) == 1 for v in row.values()):
                heappush(queue, (len(row), h))
        for j in pivot_row:
            occurrences[j].remove(i)
        rows[i] = {}
    if not live:
        return 1  # order of the trivial group
    assert len(live) == 1
    return gcd(*(abs(v) for row in rows for v in row.values()))

def exclusive_components(adj):
    """Count component-size tuples on both shores for each unordered nonedge."""
    types = Counter()
    for x, y in combinations(range(len(adj)), 2):
        if y in adj[x]:
            continue
        left, right = adj[x] - adj[y], adj[y] - adj[x]
        unvisited = left | right
        component_sizes = []
        while unvisited:
            stack = [unvisited.pop()]
            size = 0
            while stack:
                z = stack.pop()
                size += z in left
                found = adj[z] & unvisited
                stack.extend(found)
                unvisited -= found
            component_sizes.append(size)
        types[tuple(sorted(component_sizes))] += 1
    return types


def steiner_graphs():
    # Extended binary Golay octads containing coordinates 22 and 23.
    generator = sum(1 << i for i in (11, 9, 7, 6, 5, 1, 0))
    words = [0]
    for shift in range(12):
        words += [w ^ (generator << shift) for w in words]
    extended = [w | ((w.bit_count() % 2) << 23) for w in words]
    hexads = sorted(w % (1 << 22) for w in extended if w.bit_count() == 8 and w >> 22 == 3)
    assert len(hexads) == 77 and all(h.bit_count() == 6 for h in hexads)
    triples = Counter(t for h in hexads for t in combinations([i for i in range(22) if h >> i & 1], 3))
    assert len(triples) == 1540 and set(triples.values()) == {1}

    def disjoint(blocks):
        return [(i, j) for i, j in combinations(range(len(blocks)), 2) if not blocks[i] & blocks[j]]

    small = [h for h in hexads if not h & 1]
    bridges = [(22 + i, j) for i, h in enumerate(hexads) for j in range(22) if h >> j & 1]
    return [("Gewirtz", graph(56, disjoint(small)), (56, 10, 0, 2)),
            ("M22", graph(77, disjoint(hexads)), (77, 16, 0, 4)),
            ("Higman-Sims", graph(100, [(99, j) for j in range(22)] + bridges +
                                  [(22+i, 22+j) for i, j in disjoint(hexads)]), (100, 22, 0, 6))]


def check_parameters(adj, params):
    n, k, lam, mu = params
    assert len(adj) == n and all(len(s) == k for s in adj)
    for x, y in combinations(range(n), 2):
        assert len(adj[x] & adj[y]) == (lam if y in adj[x] else mu)


def torus(m, n):
    """Two directional maps with different fixed addresses."""
    dimensions = m, n
    points = list(product(range(m), range(n)))
    lifted, base, directed = [], [], {}
    for u, point in enumerate(points):
        for j in range(2):
            new = list(point)
            new[j] = (new[j] + 1) % dimensions[j]
            v = points.index(tuple(new))
            base.append((u, v))
            # f_j(t)=2t+j has fixed point -j. Reverse is its actual inverse.
            directed[u, v] = 2, j
            directed[v, u] = 3, -3*j % 5
            lifted += [(5*u+t, 5*v+(2*t+j) % 5) for t in range(5)]
        lifted += [(5*u+t, 5*u+(t+1) % 5) for t in range(5)]
    adj = graph(len(points), base)
    lift = graph(5*len(points), lifted)
    assert all(len(row) == 6 for row in lift)
    assert all(not (lift[x] & lift[y]) for x, row in enumerate(lift) for y in row)
    assert not list(squares(lift))
    def transport(path):
        s, b = 1, 0
        for u, v in zip(path, path[1:]):
            a, c = directed[u, v]
            s, b = a*s % 5, (a*b+c) % 5
        return s, b
    for face in squares(adj):
        s, b = transport(face + face[:1])
        assert s == 1 and b
    odd = [points.index((i % m, 0)) for i in range(m+1)]
    s, b = transport(odd)
    assert s in (2, 3) and sum((s*t+b) % 5 == t for t in range(5)) == 1
    return len(adj), len(lift), len(list(squares(adj))), (s,b)


def gewirtz_lifts(adj):
    certificates = json.loads(Path(__file__).with_name("voltage_gewirtz.json").read_text())
    edges = [(u, v) for u, row in enumerate(adj) for v in sorted(row) if u < v]
    tree = []
    seen, bfs = {0}, [0]
    for u in bfs:
        for v in sorted(adj[u] - seen):
            tree.append(tuple(sorted((u, v))))
            seen.add(v)
            bfs.append(v)
    assert len(tree) == 55
    masks = set()
    for cert in certificates["classes"]:
        links = {}
        lifted = [(5*u+t, 5*u+(t+1)%5) for u in range(len(adj)) for t in range(5)]
        assert len(edges) == len(cert["slopes"]) == len(cert["offsets"])
        for (u, v), s, b in zip(edges, map(int, cert["slopes"]), map(int, cert["offsets"])):
            assert s in (2, 3) and b in range(5)
            links[u, v] = s, b
            inv = pow(s, -1, 5)
            links[v, u] = inv, -inv*b % 5
            lifted += [(5*u+t, 5*v+(s*t+b)%5) for t in range(5)]
        assert all(links[e][0] == 2 for e in tree)
        assert cert["slopes"] not in masks
        masks.add(cert["slopes"])

        exponents = [1 if s == "2" else 3 for s in cert["slopes"]]
        _, _, eight_obstruction = slope_test(adj, exponents, 8)
        assert len(eight_obstruction) == 27

        offsets = Counter()
        for face in squares(adj):
            slope, bias = 1, 0
            for u, v in zip(face, face[1:]+face[:1]):
                a, b = links[u, v]
                slope, bias = a*slope % 5, (a*bias+b) % 5
            assert slope == 1 and bias
            offsets[bias] += 1

        pure_profile = Counter()
        for x in range(len(adj)):
            scale = {x: 1, **{a: links[x, a][0] for a in adj[x]}}
            shell = set(range(len(adj))) - {x} - adj[x]
            for d in shell:
                products = {scale[a]*links[a, d][0] % 5 for a in adj[x] & adj[d]}
                assert len(products) == 1
                scale[d] = products.pop()
            pure = 0
            for d in shell:
                signs = {scale[d]*links[d, b][0]*pow(scale[b],-1,5) % 5
                         for b in adj[d] & shell}
                pure += len(signs) == 1
            pure_profile[pure] += 1

        lifted = graph(5*len(adj), lifted)
        assert all(len(row) == 12 for row in lifted)
        assert not list(squares(lifted))
        assert all(not (row & lifted[y]) for row in lifted for y in row)
        shells, pentagons, counts_at_vertex = Counter(), 0, []
        for x in range(len(lifted)):
            distances = {x: 0}
            queue = deque([x])
            while queue:
                u = queue.popleft()
                for v in lifted[u] - distances.keys():
                    distances[v] = distances[u]+1
                    queue.append(v)
            assert len(distances) == len(lifted)
            shape = Counter(distances.values())
            shells[tuple(shape[j] for j in range(len(shape)))] += 1
            layer = {v for v, d in distances.items() if d == 2}
            count = sum(len(lifted[v] & layer) for v in layer)//2
            counts_at_vertex.append(count)
            pentagons += count
        assert shells == {(1, 12, 132, 135): 280}
        # Gewirtz has 180 edges in the second neighborhood of every root.
        quotient_pentagons = 56 * 180 * 2**2 // 5
        assert pentagons == 5*(56 + 10*280 + 10*630 + quotient_pentagons)
        target_range = [(290, 326), (283, 324)][len(masks)-1]
        assert (min(counts_at_vertex), max(counts_at_vertex)) == target_range
        assert pure_profile == {0: 56}
        print(f"Gewirtz lift {len(masks)}: square translations {dict(sorted(offsets.items()))}, "
              f"C8 obstruction {len(eight_obstruction)}, pure/root {dict(pure_profile)}, distance shells {dict(shells)}, "
              f"pentagons {pentagons//5}, range/root {min(counts_at_vertex)}..{max(counts_at_vertex)}")


if __name__ == "__main__":
    clebsch = graph(16, [(x,x^g) for x in range(16) for g in (1,2,4,8,15)])
    k55 = graph(10, product(range(5),range(5,10)))
    examples = [("K5,5", k55, (10,5,0,5)), ("Clebsch", clebsch, (16,5,0,2))] + steiner_graphs()
    for name, adj, params in examples:
        check_parameters(adj, params)
        face_count, rank, contradiction = slope_test(adj)
        print(f"{name}: squares={face_count} rank={rank} "
              f"contradiction_faces={len(contradiction or [])} exclusive={dict(exclusive_components(adj))}")
        order = integral_homology(adj)
        expected = {"K5,5": 1, "Gewirtz": 4, "Clebsch": 2, "M22": 2, "Higman-Sims": 2}
        assert order == expected[name]
        print(f"  integral H1 of the square complex: C{order}")
        if name == "Clebsch":
            print("Clebsch contradiction:", contradiction)
    print("C5 x C7 torus (base, lift, squares, horizontal 5-loop):", torus(5,7))

    gewirtz_lifts(steiner_graphs()[0][1])

    quotient_squares_per_root = 594 * 10
    quotient_pentagons_per_root = 594 * 50 // 2 * 5**2
    local_budget = 57 * 56**2 // 2 - 1 - 5*55 - quotient_squares_per_root//2 * 5
    assert local_budget == quotient_pentagons_per_root//5 == 74250
    print("Degree 57 conditional fixed-address budget:", local_budget)
