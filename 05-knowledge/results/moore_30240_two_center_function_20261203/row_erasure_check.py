"""Exact erased-row and projective-plane checks on one marked HS edge."""
from collections import Counter
from itertools import combinations, permutations, product


def build_chart():
    graph = [set() for _ in range(50)]

    def add(u, v):
        graph[u].add(v)
        graph[v].add(u)

    for i, a in product(range(5), repeat=2):
        add(5 * i + a, 5 * i + (a + 1) % 5)
        add(25 + 5 * i + a, 25 + 5 * i + (a + 2) % 5)
        for j in range(5):
            add(5 * i + a, 25 + 5 * j + (a + i * j) % 5)
    s, t = 0, 1
    heads = sorted(graph[s] - {t})
    columns = sorted(graph[t] - {s})
    grid = [[next(iter(graph[r] & graph[c])) for c in columns] for r in heads]
    moves = [[tuple(next(b for b, y in enumerate(grid[j]) if y == x or y in graph[x])
                    for x in grid[i]) for j in range(6)] for i in range(6)]
    return graph, s, heads, columns, grid, moves


def observed(keep, moves):
    q = len(moves)
    cells = [(i, a) for i in keep for a in range(q)]
    missing = {(i, a): set(range(q)) - {moves[i][j][a] for j in keep}
               for i, a in cells}
    neighbors = {(i, a): {(j, moves[i][j][a]) for j in keep if j != i}
                 for i, a in cells}
    demand = {x: set() for x in cells}
    for x, y in combinations(cells, 2):
        value = (x[0] != y[0] and x[1] != y[1]) - (y in neighbors[x]) - len(neighbors[x] & neighbors[y])
        assert value in (0, 1)
        if value:
            demand[x].add(y)
            demand[y].add(x)
    return missing, demand


def two_row_check(keep, hidden, moves):
    missing, demand = observed(keep, moves)
    signs = {x: {} for x in missing}
    for x, y in combinations(missing, 2):
        common = missing[x] & missing[y]
        required = y in demand[x]
        if not common:
            assert not required
            continue
        c = min(common)
        if len(common) == 2:
            assert not required
        difference = (c == max(missing[x])) ^ (c == max(missing[y])) ^ (not required)
        signs[x][y] = signs[y][x] = difference
    first = min(missing)
    orientation = {first: False}
    stack = [first]
    while stack:
        x = stack.pop()
        for y, difference in signs[x].items():
            bit = orientation[x] ^ difference
            if y in orientation:
                assert orientation[y] == bit
            else:
                orientation[y] = bit
                stack.append(y)
    assert len(orientation) == len(missing)
    a, b = hidden
    recovered = {x: sorted(missing[x])[orientation[x]] for x in missing}
    assert any(all(recovered[i, c] == moves[i][h][c] for i, c in missing) for h in hidden)
    counts = Counter(tuple(sorted(pair)) for pair in missing.values())
    for c, e in combinations(range(len(moves)), 2):
        assert 2 - counts[c, e] == (moves[a][b][c] == e) + (moves[a][b][e] == c)
    assert Counter(counts.get(pair, 0) for pair in combinations(range(6), 2)) == {0: 3, 2: 12}


def plane_stats(graph, points, lines):
    assert not points & lines
    assert len(points) == len(lines) == 7
    for half, dual in [(points, lines), (lines, points)]:
        for x in half:
            assert not graph[x] & half and len(graph[x] & dual) == 3
        for x, y in combinations(half, 2):
            assert len(graph[x] & graph[y] & dual) == 1
    outside = set(range(50)) - points - lines
    tally = Counter((len(graph[v] & points), len(graph[v] & lines)) for v in outside)
    assert tally == {(0, 0): 8, (1, 1): 28}
    far = {v for v in outside if not graph[v] & points}
    assert all(not graph[v] & far for v in far)


def boundary_check(graph, s, heads, cols, grid, moves, keep, hidden):
    missing, demand = observed(keep, moves)
    hidden_cells = set().union(*(set(grid[r]) for r in hidden))
    result = Counter()
    partitions = []
    for c in range(6):
        eligible = {x for x in missing if c in missing[x]}
        groups = {frozenset(x for x in eligible if moves[x[0]][r][x[1]] == c) for r in hidden}
        cliques = set()
        for triple in combinations(sorted(eligible), 3):
            if any(y not in demand[x] for x, y in combinations(triple, 2)):
                continue
            clique = frozenset(triple)
            cliques.add(clique)
            if clique in groups:
                result['true'] += 1
                continue
            old = {grid[i][a] for i, a in triple}
            lines = {s} | set().union(*(graph[v] & hidden_cells for v in old))
            points = old | {cols[c]} | {heads[r] for r in hidden}
            plane_stats(graph, points, lines)
            result['plane'] += 1
        covers = [cover for cover in combinations(cliques, len(hidden)) if set.union(set(), *cover) == eligible]
        partitions.append(len(covers))
    return result, partitions


def count_three_row_completions(keep, hidden, moves):
    """Enumerate old-to-new permutations, prune by exact old-pair deficits, then close three slots."""
    q = len(moves)
    alphabet = tuple(range(q))
    perms = list(permutations(alphabet))
    identity = alphabet
    missing, demand = observed(keep, moves)
    inverse = {p: tuple(p.index(a) for a in alphabet) for p in perms}
    options = {}
    for i in keep:
        eligible = [p for p in perms if all(p[a] in missing[i, a] for a in alphabet)]
        options[i] = []
        for first, second in permutations(eligible, 2):
            if any(first[a] == second[a] for a in alphabet):
                continue
            last = tuple(next(iter(missing[i, a] - {first[a], second[a]})) for a in alphabet)
            if last in inverse:
                options[i].append((first, second, last))
    target = [[None] * q for _ in alphabet]
    for i in alphabet:
        target[i][i] = identity
    for i, j in product(keep, repeat=2):
        target[i][j] = moves[i][j]

    def matches_old(i, option, earlier):
        for j in earlier:
            for a, b in product(alphabet, repeat=2):
                count = sum(p[a] == target[j][h][b] for p, h in zip(option, hidden))
                if count != ((j, b) in demand[i, a]):
                    return False
        return True

    def close():
        u, v, w = hidden
        allowed = {h: [set(alphabet) - {a} - {target[h][i][a] for i in keep} for a in alphabet]
                   for h in hidden}
        solutions = 0
        for p in perms:
            if not all(p[a] in allowed[u][a] and a in allowed[v][p[a]] for a in alphabet):
                continue
            uw = tuple(next(iter(allowed[u][a] - {p[a]})) for a in alphabet)
            vw = tuple(next(iter(allowed[v][a] - {inverse[p][a]})) for a in alphabet)
            if uw not in inverse or vw not in inverse:
                continue
            for i, j, mapping in [(u, v, p), (u, w, uw), (v, w, vw)]:
                target[i][j], target[j][i] = mapping, inverse[mapping]
            if not all(len({target[w][j][a] for j in alphabet}) == q for a in alphabet):
                continue
            if all({target[k][j][target[i][k][a]] for k in alphabet if k != j} == set(alphabet) - {a}
                   for i, j in permutations(alphabet, 2) for a in alphabet):
                solutions += 1
        return solutions

    def search(level):
        if level == len(keep):
            return close()
        i = keep[level]
        count = 0
        for option in options[i]:
            if matches_old(i, option, keep[:level]):
                for h, p in zip(hidden, option):
                    target[i][h], target[h][i] = p, inverse[p]
                count += search(level + 1)
        return count

    return search(0)


if __name__ == '__main__':
    graph, pivot, heads, columns, grid, moves = build_chart()
    alphabet = set(range(6))
    for hidden in combinations(range(6), 2):
        two_row_check(sorted(alphabet - set(hidden)), hidden, moves)
    print("One HS edge, all 15 two-row erasures: connected parity recovery and missing-cycle identity.")
    totals, partitions, completions = Counter(), Counter(), Counter()
    for hidden in combinations(range(6), 3):
        keep = sorted(alphabet - set(hidden))
        counts, covers = boundary_check(graph, pivot, heads, columns, grid, moves, keep, hidden)
        totals.update(counts)
        partitions.update(covers)
        completions[count_three_row_completions(keep, hidden, moves)] += 1
    print("All 20 three-row erasures, 120 column tests:", dict(totals))
    print("Column partition counts (number of columns):", dict(partitions))
    print("Labelled full extensions (number of erasures):", dict(completions))
    assert totals == {'true': 360, 'plane': 120} and partitions == {1: 120} and completions == {6: 20}
    from row_decoder import complete_rows

    for k in (0, 1, 2):
        for hidden in combinations(range(6), k):
            old = sorted(alphabet - set(hidden))
            principal = {(i, j): moves[i][j] for i, j in product(old, repeat=2)}
            result = complete_rows(6, old, principal)
            assert result is not None
            assert any(all(result[i, j] == moves[rho[i]][rho[j]] for i, j in product(range(6), repeat=2))
                       for perm in permutations(hidden)
                       for rho in [dict(zip(hidden, perm)) | {i: i for i in old}])
    for q, k in [(6, 2), (56, 7)]:
        old = range(q - k)
        translations = {(i, j): tuple((a + j - i) % q for a in range(q)) for i, j in product(old, repeat=2)}
        assert complete_rows(q, old, translations) is None
    print("Decoder accepts all 22 in-range HS boards and rejects the 6- and 56-symbol translation impostors.")
    from row_decoder import boundary_footprints

    for hidden in combinations(range(6), 3):
        keep = sorted(alphabet - set(hidden))
        absent, need = observed(keep, moves)
        keyed = {i * 6 + a: cs for (i, a), cs in absent.items()}
        demands = {i * 6 + a: sum(1 << (j * 6 + b) for j, b in group) for (i, a), group in need.items()}
        recovered = boundary_footprints(6, keep, 3, keyed, demands)
        expected = {(c, sum(1 << (i * 6 + a) for i, a in absent if moves[i][r][a] == c))
                    for c, r in product(range(6), hidden)}
        assert set(recovered) == expected
    assert complete_rows(2, [], {}) == {(0, 0): (0, 1), (0, 1): (1, 0), (1, 0): (1, 0), (1, 1): (0, 1)}
    q, k = 56, 8
    old = range(q - k)
    translations = {(i, j): tuple((a + j - i) % q for a in range(q)) for i, j in product(old, repeat=2)}
    assert complete_rows(q, old, translations) is None
    print("Boundary footprint decoder recovers every HS control; eight-row translation impostor rejected.")
    from math import isqrt, prod

    def cycle_types(total, least=3):
        if total == 0:
            yield ()
        for length in range(least, total + 1):
            for tail in cycle_types(total - length, length):
                yield (length,) + tail

    # det(7I - adjacency of C_m) = alpha^m + alpha^(-m) - 2,
    # where alpha and its inverse are the roots of x^2-7x+1.
    traces = [2, 7]
    for m in range(2, 60):
        traces.append(7 * traces[-1] - traces[-2])
    counts = Counter()
    for lengths in cycle_types(59):
        numerator = 64 * prod(traces[m] - 2 for m in lengths)
        assert numerator % 5 == 0
        value = numerator // 5
        square = isqrt(value) ** 2 == value
        assert square == (len(lengths) % 2 == 1)
        counts[square] += 1
    assert counts == {False: 14622, True: 14647}
    assert isqrt(64 * 6**28 * 8**29)**2 != 64 * 6**28 * 8**29
    print("Integral -8 vectors: norm squared 116 fails; 14647 of 29269 cycle types pass at 118.")
    from row_decoder import fill_from_footprints

    # At this pivot HS has enough old three-edge witnesses for the actual
    # one- and two-row erasures, even beyond the uniform sufficient inequality.
    for k in (1, 2):
        for hidden in combinations(range(6), k):
            old = sorted(alphabet - set(hidden))
            saved = {(i, j): moves[i][j] for i, j in product(old, repeat=2)}
            old_edges = {i * 6 + a: sum(1 << (j * 6 + moves[i][j][a]) for j in old if j != i)
                         for i, a in product(old, range(6))}
            feet = [(c, sum(1 << (i * 6 + a) for i, a in product(old, range(6)) if moves[i][r][a] == c))
                    for c, r in product(range(6), hidden)]
            result = fill_from_footprints(6, old, hidden, old_edges, feet, saved)
            assert result is not None and any(
                all(result[i, j] == moves[rho[i]][rho[j]] for i, j in product(range(6), repeat=2))
                for perm in permutations(hidden) for rho in [dict(zip(hidden, perm)) | {i: i for i in old}])
    print("Recovered erased edges and row names from footprints in all 21 one- and two-row HS cases.")
