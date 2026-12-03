"""Check spare-star ears, marked cycle covers and host-compatible path packings."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, islice, product
from math import prod, comb, factorial
from pathlib import Path
from random import Random
from runpy import run_path

HERE = Path(__file__).resolve().parent
routing = run_path(str(HERE.parent / "moore57_oriented_supergraphs_20261202" / "routing_check.py"))


def check_transfers():
    cycle = [(j, (j + 1) % 7) for j in range(7)]
    chords = [(3, 6), (6, 2), (5, 0), (1, 4), (0, 3), (2, 5), (1, 5)]
    donors = [(0, 1), (2, 3), (4, 5)]
    universe = set()
    for signs in range(1 << len(chords)):
        arcs = set(cycle)
        arcs.update((v, u) if signs >> j & 1 else (u, v)
                    for j, (u, v) in enumerate(chords))
        for marks in [(1,), (2,), (1, 2)]:
            extended = arcs | {(0, 7), (7, 8), (8, 9), (9, 1), (6, 8)}
            targets = {}
            sources = []
            for j in marks:
                u, v = donors[j]
                s, t = 8 + 2*j, 9 + 2*j
                sources.append(s)
                targets[t] = j
                extended.update(((s, v), (u, t), (s, 8), (8, t)))
            total = 10 + 2 * len(marks)
            observed = Counter()
            def dfs(v, used, pairing):
                if v in targets:
                    pairing = (*pairing, targets[v])
                    if len(pairing) == len(marks):
                        if len(used) == total:
                            observed[pairing] += 1
                    else:
                        start = sources[len(pairing)]
                        dfs(start, used | {start}, pairing)
                    return
                for x, y in extended:
                    if x == v and y not in used:
                        dfs(y, used | {y}, pairing)
            dfs(sources[0], {sources[0]}, ())
            predicted = Counter()
            for successor in permutations(range(7)):
                if any(successor[donors[j][0]] != donors[j][1] for j in (0, *marks)):
                    continue
                if any((i, j) not in arcs for i, j in enumerate(successor)):
                    continue
                stops = {donors[j][0]: j for j in marks}
                seen = set()
                pairing = []
                for j in marks:
                    v = donors[j][1]
                    while v not in stops:
                        assert v not in seen
                        seen.add(v)
                        v = successor[v]
                    seen.add(v)
                    pairing.append(stops[v])
                if len(seen) == 7:
                    predicted[tuple(pairing)] += 1
            assert observed == predicted
            universe.update(observed)
    assert {(1, 2), (2, 1)} <= universe
    print("128 core chord orientations; every active subset and endpoint permutation passed")


def check_packing(cycle, labels, d):
    """labels maps only nonanchor leaves to their true anchor-transport labels."""
    q = d - 1
    donors = []
    used = set()
    arcs = list(zip(cycle, cycle[1:] + cycle[:1]))
    for x, y in arcs:
        if x in labels and y in labels and x not in used and y not in used:
            assert labels[x] != labels[y]
            donors.append((x, y))
            used.update((x, y))
            if len(donors) == q//2:
                break
    assert len(donors) == q//2
    allocated = {}
    def assign(x, seen):
        for j in range(q):
            if j == labels[x] or j in seen:
                continue
            seen.add(j)
            if j not in allocated or assign(allocated[j], seen):
                allocated[j] = x
                return True
        return False
    for x in sorted(used):
        assert assign(x, set())
    n = len(cycle)
    hub = n
    leaf = {x: n + 1 + j for j, x in allocated.items()}
    x, y = donors[0]
    modified = dict(arcs)
    modified.update({x: leaf[x], leaf[x]: hub, hub: leaf[y], leaf[y]: y})
    assert len(modified) == n + 3
    kmax = len(donors)-1
    rng = Random(57)
    masks = list(range(1, 2**kmax)) if kmax < 8 else [
        (1 << k) - 1 for k in range(1, kmax+1)
    ] + [rng.randrange(1, 1 << kmax) for _ in range(100)]
    for mask in masks:
        successor = modified.copy()
        starts = []
        for j, (u, v) in enumerate(donors[1:]):
            if mask >> j & 1:
                successor[u] = leaf[u]
                successor[leaf[v]] = v
                starts.append(leaf[v])
        seen = set()
        for v in starts:
            while v not in seen:
                seen.add(v)
                if v not in successor:
                    break
                v = successor[v]
            else:
                raise AssertionError("paths meet or close")
        assert len(seen) == n + 3 + 2 * len(starts)
        assert len(seen) <= n + q + 1


def packing_controls():
    graph = routing["hoffman_singleton"]()
    d = 7
    for root in range(50):
        heads = sorted(graph[root])
        fibres = [sorted(graph[h]-{root}) for h in heads]
        def matching(i, j):
            return [next(k for k, y in enumerate(fibres[j]) if y in graph[x]) for x in fibres[i]]
        seq = routing["route"]([matching(i, (i+1) % d) for i in range(d)], matching(0, 2))
        sites = heads + sum(fibres, []) + [root]
        labels = {fibres[i][b]: a for i in range(1, d) for a, b in enumerate(matching(0, i))}
        cycle = [sites[j] for j in seq]
        assert all(y in graph[x] for x,y in zip(cycle, cycle[1:] + cycle[:1]))
        check_packing(cycle, labels, d)
    # A full-size genuine U_57 ring. Only its selected edges are required here.
    d = 57
    q = d-1
    identity = list(range(q))
    shift = identity[1:]+identity[:1]
    cycle = routing["route"]([identity]+[shift]*(d-2)+[identity], identity)
    labels = {d+i*q+j: j for i in range(1,d) for j in range(q)}
    check_packing(cycle, labels, d)
    print("packing: all 50 Hoffman–Singleton roots; 127 full-size host subsets")


def lift_controls(d, limit):
    q = d-1
    n = d*d+1
    root, hub = n-1, n
    def neighbors(u, v):
        if u == v:
            return False
        if v < u:
            return neighbors(v, u)
        if u < d:
            return v == root or (d <= v < root and (v-d)//q == u)
        if u == root:
            return v == hub
        if u == hub:
            return v > hub
        if u > hub or v == root or v == hub:
            return False
        branch, label = divmod(u-d, q)
        other, j = divmod(v-d, q) if v < n else (d, v-n-1)
        return branch != other and ((label == j) == (branch == 0))
    def paths(path):
        if len(path) == n:
            yield path
        else:
            for v in range(n):
                if v not in path and (not path or neighbors(path[-1],v)):
                    yield from paths(path+[v])
    rng = Random(2307)
    checks = 0
    for p in islice(paths([]), limit):
        for directed in (False, True):
            arcs = set(zip(p,p[1:]))
            for x in range(n+q+1):
                for y in range(max(n, x+1), n+q+1):
                    if neighbors(x,y):
                        if not directed or rng.randrange(2):
                            arcs.add((x,y))
                            if not directed:
                                arcs.add((y,x))
                        else:
                            arcs.add((y,x))
            def admissible(word):
                return all(pair in arcs for pair in zip(word,word[1:]))
            @lru_cache(None)
            def walk(old, remaining, last):
                if old == n-1:
                    return int(not remaining)
                result = 0
                if (last,p[old+1]) in arcs:
                    result += walk(old+1, remaining, p[old+1])
                for j in remaining:
                    if (last,j) in arcs:
                        result += walk(old, remaining-{j}, j)
                return result
            spare = frozenset(range(hub,hub+q+1))
            exact = walk(0, spare, p[0])
            predicted = 0
            leaves = spare-{hub}
            for gap, (x,y) in enumerate(zip(p,p[1:])):
                words = [word for a in leaves for word in ((a,hub),(hub,a))]
                words += [(a,hub,b) for a,b in permutations(leaves,2)]
                for word in words:
                    if not admissible((x,*word,y)):
                        continue
                    unused = leaves-set(word)
                    coefficients = Counter({frozenset(): 1})
                    for i,(u,v) in enumerate(zip(p,p[1:])):
                        if i == gap:
                            continue
                        nxt = coefficients.copy()
                        for a in unused:
                            if admissible((u,a,v)):
                                for chosen, count in coefficients.items():
                                    if a not in chosen:
                                        nxt[chosen|{a}] += count
                        coefficients = nxt
                    predicted += coefficients[unused]
            assert predicted == exact
            checks += 1
    print(f"d={d}: {checks} directed/undirected lift comparisons")


def maximum_edge_extensions(q):
    counts = [1]
    for k in range(1, q + 1):
        counts.append(sum(comb(k - 1, j - 1) * (-1)**(j - 1) * factorial(j - 1)
                          * (q * (q - j) + int(j == 1)) * counts[k - j]
                          for j in range(1, k + 1)))
    return counts[-1]


if __name__ == "__main__":
    lift_controls(3, 240)
    lift_controls(4, 20)
    for q in (2, 3, 4):
        options = [[(-1, i)] + [(branch, j) for branch in range(q)
                                for j in range(q) if j != i] for i in range(q)]
        assert maximum_edge_extensions(q) == sum(len(set(a)) == q for a in product(*options))
    count = str(maximum_edge_extensions(56))
    assert len(count) == 196 and count.startswith("142038949757")
    print("Maximum-edge girth-five extensions for one embedded degree-57 core:", count)
    check_transfers()
    packing_controls()
    assert 56*55*prod(range(2911-54,2912)) > 10**160 * 2**112
    assert 3022*54*54*53*prod(range(2911-52,2912)) > 10**153 * 3250*56*2**108
