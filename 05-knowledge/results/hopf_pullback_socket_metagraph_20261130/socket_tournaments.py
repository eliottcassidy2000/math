"""Verify the endpoint-compatible alternatives and five-site colored graphs."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
from runpy import run_path


def chords(n):
    return [(i, j) for i, j in combinations(range(n), 2) if j > i + 1]


def permute_bits(word, targets):
    return sum(((word >> i) & 1) << target for i, target in enumerate(targets))


def reflection(n, pairs):
    return [pairs.index((n - 1 - j, n - 1 - i)) for i, j in pairs]


def rows_from(word, n, pairs):
    rows = [0] * n
    for i, j in combinations(range(n), 2):
        backward = j > i + 1 and ((word >> pairs.index((i, j))) & 1)
        tail, head = (j, i) if backward else (i, j)
        rows[tail] |= 1 << head
    return rows


def canon(rows):
    # A second way to recover the ordinary tournament isomorphism classes:
    # minimize the entire orientation over all vertex labels.
    return min(sum(((rows[p[i]] >> p[j]) & 1) << k
                   for k, (i, j) in enumerate(combinations(range(len(rows)), 2)))
               for p in permutations(range(len(rows))))


def triangle_count(rows):
    return sum(len({(rows[i] >> j) & 1, (rows[j] >> k) & 1,
                    (rows[k] >> i) & 1}) == 1
               for i, j, k in combinations(range(len(rows)), 3))


def graph_keys(matching, axis, fibers):
    # Blue means that the presentation itself is reflection-fixed.
    # Loop edges count twice towards the corresponding colored degree.
    degree = defaultdict(lambda: [0, 0])
    matrix = Counter()
    for word, partner in enumerate(matching):
        if word > partner:
            continue
        i, j = sorted((fibers[word], fibers[partner]))
        color = int(axis[word] == word)
        matrix[i, j, color] += 1
        degree[i][color] += 1
        degree[j][color] += 1
    groups = defaultdict(list)
    for i, degree_pair in sorted(degree.items()):
        groups[tuple(degree_pair)].append(i)
    name_key = tuple(sorted(matrix.items()))

    def matrix_key(order):
        result = []
        for i, u in enumerate(order):
            for v in order[i:]:
                a, b = sorted((u, v))
                result.extend(matrix[a,b,color] for color in range(2))
        return tuple(result)

    # Color-preserving vertex isomorphisms preserve both degrees.
    unlabelled = min(matrix_key(sum(group_order, ())) for group_order in product(
        *(permutations(groups[g]) for g in sorted(groups))))
    return name_key, unlabelled


def census_five():
    n = 5
    pairs = chords(n)
    j_bit = 1 << pairs.index((0, n-1))
    full = (1 << len(pairs)) - 1
    short = full ^ j_bit
    axis_perm = reflection(n, pairs)
    axis = [permute_bits(x, axis_perm) for x in range(full+1)]
    rows = [rows_from(x, n, pairs) for x in range(full+1)]
    ordinary = [canon(a) for a in rows]
    merged = [min(a, ordinary[axis[i]]) for i, a in enumerate(ordinary)]
    assert (len(set(ordinary)), len(set(merged))) == (12, 10)
    orbits = []
    orbit_index = {}
    for y in range(full + 1):
        if y & j_bit or y in orbit_index:
            continue
        orbit = {y, y^short, axis[y], axis[y^short]}
        for member in orbit:
            orbit_index[member] = len(orbits)
        orbits.append(orbit)
    assert Counter(map(len, orbits)) == {2: 4, 4: 6}
    graphs = [Counter() for _ in range(4)]
    gate_graphs = [set() for _ in graphs]
    defect = Counter()
    actual_keys = None
    for switches in range(1 << len(orbits)):
        matching = []
        for word in range(full+1):
            lift = (switches >> orbit_index[word & short]) & 1
            matching.append((word ^ short) ^ (j_bit if lift else 0))
        assert all(matching[matching[x]] == x and matching[x] != x and
                   matching[x] != axis[x] and axis[matching[x]] == matching[axis[x]]
                   for x in range(full+1))
        assert all(((x ^ matching[x]) & short) == short for x in range(full+1))
        same_blue = same_black = 0
        for x, mate in enumerate(matching):
            if x < mate and not ((x ^ mate) & j_bit):
                if x == axis[x]:
                    same_blue += 1
                else:
                    same_black += 1
        defect[same_blue, same_black] += 1
        keys = (*graph_keys(matching, axis, ordinary), *graph_keys(matching, axis, merged))
        for table, key in zip(graphs, keys):
            table[key] += 1
        if matching[0] == full:
            for table, key in zip(gate_graphs, keys):
                table.add(key)
        if switches == (1 << len(orbits))-1:
            actual_keys = keys
    assert defect == {(2*a, 4*b): comb(4,a)*comb(6,b) for a in range(5) for b in range(7)}
    assert [len(t) for t in graphs] == [256]*4
    assert [len(t) for t in gate_graphs] == [128]*4
    assert [t[key] for t, key in zip(graphs, actual_keys)] == [4]*4
    assert all(set(t.values()) == {4} for t in graphs)
    actual = [x ^ full for x in range(full+1)]
    invisible = []
    for orbit in orbits:
        other = [mate ^ (j_bit if (x & short) in orbit else 0)
                 for x, mate in enumerate(actual)]
        if graph_keys(other, axis, ordinary)[0] == actual_keys[0]:
            invisible.append(orbit)
    assert invisible == [{1,27,32,58}, {9,19,40,50}]
    print('All choices / graph keys ordinary named, unnamed, merged named, unnamed')
    print(1 << len(orbits), [len(t) for t in graphs])
    print('Same actual gate: graph keys', [len(t) for t in gate_graphs])
    print('Multiplicity of the genuine graph', [t[key] for t, key in zip(graphs, actual_keys)])
    return invisible


def six_site_obstruction(invisible):
    results = Path(__file__).resolve().parent.parent
    census = run_path(str(results/'metagraph_parallel_bundles_dyadic_nodes_20261130'/'replay.py'))['census']
    pairs, full, named, _, reflect = census(6)
    merged = [min(named[x], named[reflect(x)]) for x in range(full+1)]
    top = 1 << pairs.index((0,5))
    shorter = full ^ top
    pairs5 = chords(5)
    erase_outer = ((1 << len(pairs5))-1) ^ (1 << pairs5.index((0,4)))

    def key(x,y):
        return (*sorted((merged[x], merged[y])), x == reflect(x))

    real = Counter(key(x,x^full) for x in range(full+1) if x < (x^full))
    for modified, witness in [(1,1), (2,17), (3,1)]:
        def shorter_partner(y):
            mate = y ^ shorter
            for start in (0,1):
                w = sum(((y >> pairs.index((start+i,start+j))) & 1) << k
                        for k,(i,j) in enumerate(pairs5))
                if any(modified & (1 << i) and (w & erase_outer) in o
                       for i,o in enumerate(invisible)):
                    mate ^= 1 << pairs.index((start,start+4))
            return mate

        orbit = {witness, reflect(witness), shorter_partner(witness), reflect(shorter_partner(witness))}
        excluded = []
        for lift in (0,top):
            required = Counter()
            for y in orbit:
                for b in (0,top):
                    x = y | b
                    mate = shorter_partner(x) ^ lift
                    if x < mate:
                        required[key(x,mate)] += 1
            missing = sorted(k for k,c in required.items() if c > real[k])
            assert missing and real[missing[0]] == 0
            excluded.append(missing[0])
        print('Modified five-site orbits', modified, 'force absent six-site lines', excluded)


def test_gate():
    for n in range(3, 15):
        pairs = chords(n)
        full = (1 << len(pairs)) - 1
        alternative = full ^ (1 << pairs.index((0, n-1)))
        got = triangle_count(rows_from(full, n, pairs))
        alt = triangle_count(rows_from(alternative, n, pairs))
        assert got == n-2
        if n >= 4:
            assert alt == got + n-4
    for n in range(5, 8):
        pairs = chords(n)
        m, f = len(pairs), (n-1)//2
        short = ((1 << m)-1) ^ (1 << pairs.index((0,n-1)))
        reflect = reflection(n,pairs)
        is_twin = set()
        axis_twin = 0
        tested_orbits = set()
        for y in range(1 << m):
            if y & ~short:
                continue
            reflected = permute_bits(y, reflect)
            tested_orbits.add(min(y,y^short,reflected,reflected^short))
            rows = rows_from(y,n,pairs)
            if any(((rows[0] ^ rows[-1]) >> i) & 1 for i in range(1,n-1)):
                continue
            is_twin.add(y)
            axis_twin += y == reflected
        assert all(y^short not in is_twin for y in is_twin)
        count_twin = 1 << (m-n+1)
        inner_m, inner_f = len(chords(n-2)), (n-3)//2
        fixed_twin = 0 if n % 2 else 1 << ((n-4)//2+(inner_m+inner_f)//2)
        assert (len(is_twin), axis_twin) == (count_twin, fixed_twin)
        fixed = 1 << ((m+f-2)//2)
        assert len(tested_orbits) == ((1 << (m-1)) + fixed)//4
        print('size', n, 'extension bits', len(tested_orbits),
              'invisible twin switches', (len(is_twin)+axis_twin)//2)


if __name__ == '__main__':
    test_gate()
    six_site_obstruction(census_five())
