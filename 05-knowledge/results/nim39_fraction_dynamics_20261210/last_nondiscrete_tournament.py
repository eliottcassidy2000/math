"""Triangle topology extrema by labeled enumeration and two constructive descents."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from math import comb


def maximum(n):
    return (n**3 - (1 if n % 2 else 4) * n) // 24


def deficit(n):
    return comb((n - 1) // 2, 2)


def component_sizes(rows):
    n = len(rows)
    reach = [row | (1 << i) for i, row in enumerate(rows)]
    for j in range(n):
        for i in range(n):
            if reach[i] & (1 << j):
                reach[i] |= reach[j]
    components = set()
    for i in range(n):
        mutual = tuple(j for j in range(n)
                       if (reach[i] & (1 << j)) and (reach[j] & (1 << i)))
        components.add(mutual)
    return tuple(sorted(map(len, components)))


def exhaust(n):
    pairs = list(combinations(range(n), 2))
    triples = [(t, sum(1 << v for v in t)) for t in combinations(range(n), 3)]
    full = (1 << n) - 1
    levels = defaultdict(set)
    for code in range(1 << len(pairs)):
        rows = [0] * n
        for i, (a, b) in enumerate(pairs):
            if code & (1 << i):
                a, b = b, a
            rows[a] |= 1 << b
        neighborhoods = [full] * n
        count = 0
        for triple, mask in triples:
            if all((rows[v] & mask).bit_count() == 1 for v in triple):
                count += 1
                for v in triple:
                    neighborhoods[v] &= mask
        nondiscrete = any(mask != 1 << v for v, mask in enumerate(neighborhoods))
        degrees = [row.bit_count() for row in rows]
        extremal = False
        for scores in (degrees, [n - 1 - d for d in degrees]):
            ordered = sorted(scores)
            extremal |= ordered[0] == 1 and ordered[-1] - ordered[1] <= 1
        assert (nondiscrete and count == maximum(n) - deficit(n)) == extremal
        if nondiscrete:
            levels[component_sizes(rows)].add(count)
    for sizes, counts in levels.items():
        low = sum(m - 2 for m in sizes if m > 1)
        high = sum(maximum(m) for m in sizes)
        if 1 not in sizes:
            high -= min(map(deficit, sizes))
        assert counts == set(range(low, high + 1))
    all_levels = set.union(*levels.values())
    assert all_levels == set(range(maximum(n) - deficit(n) + 1))
    print(f"order {n}: {1 << len(pairs)} labeled tournaments, last {max(all_levels)}")


def extremizer(n):
    m = n - 1
    ring = m if m % 2 else m + 1
    core = [sum(1 << j for j in range(m) if 1 <= (j - i) % ring <= ring // 2)
            for i in range(m)]
    w = max(range(m), key=lambda i: core[i].bit_count())
    core = [row if i == w else row | (1 << m) for i, row in enumerate(core)]
    return core + [1 << w], w


def check_path(n, preserve_strength):
    rows, w = extremizer(n)
    v = n - 1
    expected = maximum(n) - deficit(n)
    while True:
        degrees = [row.bit_count() for row in rows]
        count = comb(n, 3) - sum(comb(d, 2) for d in degrees)
        assert count == expected and rows[v] == 1 << w
        if preserve_strength:
            total = 0
            for size, degree in enumerate(sorted(degrees)[:-1], 1):
                total += degree
                assert total > comb(size, 2)
        # A core vertex has T-degree one plus its adjusted H-degree.
        # Equality of T-degrees inside the core implements either descent.
        seen = {}
        for a, score in enumerate(degrees[:-1]):
            if preserve_strength and not (1 < score < n - 2):
                continue
            if score in seen:
                b = seen[score]
                rows[a] ^= 1 << b
                rows[b] ^= 1 << a
                expected -= 1
                break
            seen[score] = a
        else:
            break
    assert expected == (n - 2 if preserve_strength else 0)


def score_candidates(n):
    levels = defaultdict(list)

    def visit(prefix, left, total):
        if not left:
            if not total:
                triangles = comb(n, 3) - sum(comb(score, 2) for score in prefix)
                levels[triangles].append(prefix)
            return
        lower = max(prefix[-1] if prefix else 2, total - (n - 3) * (left - 1))
        upper = min(n - 3, total // left)
        for degree in range(lower, upper + 1):
            k = len(prefix) + 1
            if k < n and sum(prefix) + degree <= comb(k, 2):
                continue
            visit((*prefix, degree), left - 1, total - degree)

    visit((), n, comb(n, 2))
    return levels


def realize_scores(scores):
    n = len(scores)
    rows = [0] * n
    active = sorted((score, i) for i, score in enumerate(scores))
    while active:
        (score, i), *remaining = active
        losers = remaining[:score]
        winners = remaining[score:]
        for _, j in losers:
            rows[i] |= 1 << j
        for _, j in winners:
            rows[j] |= 1 << i
        active = sorted(losers + [(degree - 1, j) for degree, j in winners])
    assert tuple(row.bit_count() for row in rows) == scores
    return rows


def discrete_and_triangles(rows, triples):
    n = len(rows)
    meets = [(1 << n) - 1] * n
    triangles = []
    for a, b, c in triples:
        forward = (rows[a] >> b & 1, rows[b] >> c & 1, rows[c] >> a & 1)
        if forward[0] == forward[1] == forward[2]:
            mask = (1 << a) | (1 << b) | (1 << c)
            triangles.append((a, b, c))
            for v in (a, b, c):
                meets[v] &= mask
    return all(mask == 1 << v for v, mask in enumerate(meets)), triangles


def count_has_witness(n, count, candidates, triples):
    for try_switch in (False, True):
        for scores in candidates:
            rows = realize_scores(scores)
            discrete, triangles = discrete_and_triangles(rows, triples)
            if discrete:
                assert count == len(triangles) and component_sizes(rows) == (n,)
                return True
            if try_switch:
                for a, b, c in triangles:
                    changed = rows.copy()
                    changed[a] ^= (1 << b) | (1 << c)
                    changed[b] ^= (1 << a) | (1 << c)
                    changed[c] ^= (1 << a) | (1 << b)
                    discrete, alternate = discrete_and_triangles(changed, triples)
                    if discrete:
                        assert count == len(alternate) and component_sizes(changed) == (n,)
                        return True
    return False


def check_discrete_levels():
    from tournament_separation import construction

    holes = {8: {13}, 9: {16}, 10: {15}}
    for n in range(5, 17):
        candidates = score_candidates(n)
        triples = list(combinations(range(n), 3))
        missing = set(range(min(candidates), maximum(n) + 1)) - candidates.keys()
        assert missing == holes.get(n, set())
        assert all(count_has_witness(n, c, bucket, triples) for c, bucket in candidates.items())
        print(f"Strong discrete levels at {n}: {min(candidates)}–{maximum(n)}, holes {sorted(missing)}")
    for n in range(10, 33):
        triples = list(combinations(range(n), 3))
        edges = construction(n)
        rows = [sum(1 << j for i, j in edges if i == v) for v in range(n)]
        for k in range((n - 10) // 3 + 1):
            if k:
                a = 5 + 3 * (k - 1)
                rows[a] ^= 1 << (a + 2)
                rows[a + 2] ^= 1 << a
            discrete, triangles = discrete_and_triangles(rows, triples)
            assert discrete and component_sizes(rows) == (n,)
            assert len(triangles) == n + 4 + k


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--discrete", action="store_true", help="also check strong discrete spectra")
    if parser.parse_args().discrete:
        check_discrete_levels()
    for size in range(3, 7):
        exhaust(size)
    for size in range(3, 33):
        check_path(size, preserve_strength=False)
        check_path(size, preserve_strength=True)
    print("Both single-edge descents passed at every order from 3 through 32.")
