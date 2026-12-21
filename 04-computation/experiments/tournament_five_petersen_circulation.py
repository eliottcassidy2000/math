"""Five-vertex tournaments on the marked 125 Petersen charts, standard library only."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

V = range(5)
P = tuple(permutations(V))
A = tuple(tuple((a*i+b) % 5 for i in V) for a in range(1, 5) for b in V)
D = tuple(p for p in A if (p[1]-p[0]) % 5 in (1, 4))
PAIRS = tuple(combinations(V, 2))
LINKS = tuple(combinations(range(6), 2))


def check(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def cyclic(q):
    return min(q[i:]+q[:i] for i in range(4))


def chart(p):
    return tuple(sorted(cyclic(tuple(p[(i+j) % 5] for j in (0, 1, 3, 2)))
                        for i in V))


def markings():
    atlas = Counter(map(chart, P))
    check(len(atlas) == 6 and set(atlas.values()) == {20})
    check(set(p for p in P if chart(p) == chart(tuple(V))) == set(A))
    facets = defaultdict(list)
    for i, row in enumerate(sorted(atlas)):
        for q in row:
            facets[min(q, cyclic(q[::-1]))].append((i, q))
    links = {}
    for data in facets.values():
        check(len(data) == 2)
        (i, q), (j, r) = data
        check(i < j and cyclic(q[::-1]) == r and (i, j) not in links)
        links[i, j] = q
    check(set(links) == set(LINKS))
    return [links[e] for e in LINKS]


def atlas_check():
    # Enumerate simple cycles of length <=8 modulo translation of their start.
    for k in range(2, 125, 5):
        def neighbors(v):
            i, layer = v
            delta = k if layer else 1
            return (((i+delta) % 125, layer), ((i-delta) % 125, layer),
                    (i, 1-layer))

        def visit(path):
            for v in neighbors(path[-1]):
                if v == path[0] and len(path) >= 3:
                    yield path
                elif len(path) < 8 and v not in path:
                    yield from visit(path+[v])

        cycles = [p for layer in range(2) for p in visit([(0, layer)])]
        if min(map(len, cycles)) != 8:
            continue
        expected = chart(tuple(V))
        check(len(cycles) == 16)
        for layer in range(2):
            at = Counter()
            for path in cycles:
                if path[0][1] == layer:
                    at[path[1]] += 1
                q = tuple(i % 5 for (i, a), (j, b) in zip(path, path[1:]+path[:1])
                          if a == b)
                check(len(q) == 4)
                check(cyclic(q) in expected or cyclic(q[::-1]) in expected)
            check(sorted(at.values()) == [2, 2, 4] and at[0, 1-layer] == 4)
        yield k


def matrix(t):
    x = [[0]*5 for _ in V]
    for (i, j), a in zip(PAIRS, t):
        x[i][j], x[j][i] = a, -a
    return x


def canonical(x, group):
    return min(tuple(x[p[i]][p[j]] for i, j in PAIRS) for p in group)


def rotate_cuts(x):
    results = set()
    for subset in range(1, 32):
        u = [subset >> i & 1 for i in V]
        y = tuple(x[i][j]-2*(u[i]-u[j]) for i, j in PAIRS)
        if set(y) <= {-1, 1}:
            results.add(y)
    return results


def readings(x, quads):
    c = []
    pullback = [[0]*5 for _ in V]
    flow = [0]*6
    E = [0]*6
    for (a, b), q in zip(LINKS, quads):
        seq = tuple(zip(q, q[1:]+q[:1]))
        h = sum(x[i][j] for i, j in seq)//2
        c.append(h)
        E[a] += h*h
        E[b] += h*h
        flow[a] += h
        flow[b] -= h
        for i, j in seq:
            pullback[i][j] += h
            pullback[j][i] -= h
    check(not any(flow))
    d = [sum(r) for r in x]
    check(all(5*x[i][j] == d[i]-d[j]+pullback[i][j] for i, j in PAIRS))
    check(sum(E) == 50-sum(u*u for u in d))
    cyclic_count = sum(x[i][j] == x[j][k] == x[k][i] for i, j, k in combinations(V, 3))
    check(sum(E) == 10+8*cyclic_count)
    score = [(u+4)//2 for u in d]
    charge = tuple((a-score[0]) % 5 for a in score)
    check((sum(a*a for a in charge)+2*cyclic_count) % 5 == 0)
    return tuple(c), tuple(sorted(E)), tuple(sorted(score)), charge, cyclic_count


def run():
    good = list(atlas_check())
    check(len(good) == 21 and [k for k in good if k*k % 125 == 124] == [57])
    check({(-pow(k, -1, 125)) % 125 for k in good} == set(good))
    print("marked girth-eight steps", good)
    quads = markings()
    affine, dihedral, labels = defaultdict(set), defaultdict(set), Counter()
    curls, packets, zero = defaultdict(set), defaultdict(Counter), set()
    fingerprints, spectra = {}, {}
    for t in product((-1, 1), repeat=10):
        x = matrix(t)
        a = canonical(x, P)
        affine[a].add(canonical(x, A))
        dihedral[a].add(canonical(x, D))
        labels[a] += 1
        c, energy, score, charge, r = readings(x, quads)
        if energy[0] == 0:
            check(energy[1] > 0)
            zero.add(t)
        curls[c].add(t)
        packets[r][charge] += 1
        key = score, energy.count(4)
        check(fingerprints.setdefault(key, a) == a)
        check(spectra.setdefault(a, (key, energy)) == (key, energy))
    check(len(labels) == len(fingerprints) == 12)
    check(len(curls) == 728 and len(zero) == 144)
    check(len({e for key, e in spectra.values()}) == 9)
    check(sum(map(len, affine.values())) == 52)
    check(sum(map(len, dihedral.values())) == 104)
    for panel in curls.values():
        check(rotate_cuts(matrix(next(iter(panel)))) == panel)
    sizes = [24, 20, 30, 30, 20, 1]
    copies = [5, 6, 8, 8, 14, 24]
    check(len(set().union(*packets.values())) == 125)
    for r in range(6):
        check(len(packets[r]) == sizes[r] and set(packets[r].values()) == {copies[r]})
    print("representative score h energies labels affine dihedral")
    for a in sorted(labels, key=lambda a: spectra[a]):
        (score, h), energy = spectra[a]
        k = len(affine[a])
        check(k == (6 if labels[a] == 120 else 2) and len(dihedral[a]) == 2*k)
        print(''.join('1' if y == 1 else '0' for y in a), ''.join(map(str, score)),
              h, energy, labels[a], k, 2*k)
    print("signed arrays", len(curls), "fiber sizes", sorted(Counter(map(len, curls.values())).items()))
    print("charges by cyclic count", list(zip(sizes, copies)))


if __name__ == '__main__':
    run()
