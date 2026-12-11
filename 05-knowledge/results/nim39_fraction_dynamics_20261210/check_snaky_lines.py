"""Native four-placement line tests. The optional input is the corrected four-turn catalogue."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from functools import cache
from pathlib import Path
import sys

from check_snaky_eight import OFFSETS, residual_board, touching_one, win_three, win_two
from check_snaky_nine import forks


def masks(edges):
    edges = tuple(edges)
    cells = sorted(set().union(*edges))
    idx = {v: 1 << i for i, v in enumerate(cells)}
    return {sum(idx[v] for v in e) for e in edges}


def oblique_lines():
    counts = []
    for m in range(1, 5):
        cases = defaultdict(set)
        for target in OFFSETS:
            # Center the first Maker stone at the origin. The old line has x-m*y=c.
            height = {v: v[1] - m * v[0] for v in target}
            for c, count in Counter(height.values()).items():
                if c > 0 and count == 2:
                    cases[c].add(tuple(v for v in target if v != (0, 0) and height[v] != c))
        row = []
        for c, edges in sorted(cases.items()):
            assert all(len(e) == 3 for e in edges) and not win_three(masks(edges))
            row.append((c, len(edges)))
        counts.append(row)
    assert counts == [[(1, 10), (2, 4), (3, 2)], [(1, 6), (2, 2)],
                      [(1, 5), (2, 2), (3, 1)], [(1, 2), (2, 1), (3, 1)]]
    print('Oblique first-move classes and target counts', counts)


def three_after(shape, blocked):
    idx, edges = residual_board(tuple(sorted(shape)), 3)
    bit = idx.get(blocked, 0)
    return win_three({e for e in edges if not (e & bit)})


def vulnerability(triple):
    initial = tuple((0, x) for x in triple)
    possible = residual_board(initial, 4)[0]
    failures = None
    for x in possible:
        q = (*initial, x)
        if not three_after(q, None):
            continue
        bad = {x} | {b for b in residual_board(tuple(sorted(q)), 3)[0] if not three_after(q, b)}
        failures = bad if failures is None else failures & bad
    assert failures is not None and all(r == 0 for r, _ in failures)
    return {x for _, x in failures}


def horizontal_lines(path):
    families = defaultdict(set)
    oblique_deletions = []
    for line in Path(path).read_text().splitlines():
        if line.startswith('W '):
            shape = tuple(map(int, line.split()[1:]))
            vertices = [(v % 128, v // 128) for v in shape]
            for x in vertices:
                rem = [v for v in vertices if v != x]
                (a, b), (d, e) = rem[:2]
                if d != a and e != b and all((u - a)*(e - b) == (v - b)*(d - a) for u, v in rem):
                    oblique_deletions.append((rem, x))
            if max(shape) < 64:
                families[len(shape)].add(shape)
    assert families[4] == {(0, 1, 2, 3)} and families[5] == {(0, 2, 3, 4, 6)}
    assert oblique_deletions == [([(0, 0), (1, 1), (2, 2), (3, 3)], (2, 1))]
    assert len(families[6]) == 43
    scores = {q: vulnerability(q) for q in [(0, 1, 2), (0, 1, 3), (0, 2, 3)]}
    assert list(scores.values()) == [{-1, 3}, {-1, 2, 4}, {-1, 1, 4}]

    def blockers(triple):
        origin = min(triple)
        q = tuple(sorted(x - origin for x in triple))
        return {origin + v for v in scores[q]} if q in scores else None

    mixed = []
    for q in sorted(families[6]):
        for a in combinations(q, 3):
            b = set(q) - set(a)
            first, second = blockers(a), blockers(b)
            if first is not None and second is not None and first.isdisjoint(second):
                break
        else:
            mixed.append(q)
    assert mixed == [(0, 1, 2, 4, 5, 6), (0, 1, 2, 4, 5, 7), (0, 1, 2, 4, 6, 7),
                     (0, 1, 3, 5, 6, 8), (0, 1, 3, 5, 7, 8), (0, 2, 3, 5, 6, 8)]
    m = tuple((0, x) for x in mixed[0])
    b = (0, 3)
    replies = {x for x in residual_board(m, 4)[0] if x != b and three_after((*m, x), b)}
    assert replies == {(0, -1), (0, 7)}
    print('Shared-blocker exceptions', mixed)


def first_player_three(edges, blocked=None):
    """Maker moves first; the remaining two-turn position has Breaker first."""
    live = [e for e in edges if blocked not in e]
    if frozenset() in live:
        return True
    for x in set().union(*live):
        after = [e - {x} for e in live if len(e - {x}) <= 2]
        if win_two(masks(after)):
            return True
    return False


def line_five():
    origin = (0, 0)
    outcomes = {}
    classifications = 0
    for along in range(1, 9):
        for rise in range(1, along + 1):
            if gcd(along, rise) != 1:
                continue

            def height(v):
                return rise * v[1] - along * v[0]

            # With the extra stone at the origin, a target having two old line
            # points leaves a triple; a target having one leaves a four-set.
            local = defaultdict(lambda: (set(), set()))
            for e in OFFSETS:
                for c in {height(v) for v in e} - {0}:
                    remaining = frozenset(v for v in e if v != origin and height(v) != c)
                    local[c][len(remaining) - 3].add(remaining)

            winners = []
            for c in sorted(h for h in local if h > 0):
                classifications += 1
                triples, fours = local[c]
                failed = None
                if first_player_three(triples):
                    # A translation arbitrarily far along the line can build a
                    # second urgent copy unless the first has already been killed.
                    failed = {b for b in set().union(*triples) if not first_player_three(triples, b)}
                    assert failed
                for x in ((r, k) for r in range(-8, 9) for k in range(-8, 9)):
                    if x == origin or height(x) == c:
                        continue
                    edges = {e - {x} for e in triples}
                    edges |= {e - {x} for e in fours if x in e}
                    remote_triples = local.get(c - height(x), ((), ()))[0]
                    for e in remote_triples:
                        shifted = frozenset((r + x[0], k + x[1]) for r, k in e)
                        edges.add(shifted - {origin})
                    if not edges:
                        continue
                    sites = sorted(set().union(*edges))
                    idx = {p: 1 << j for j, p in enumerate(sites)}
                    raw = {sum(idx[p] for p in e) for e in edges}
                    if not win_three(raw):
                        continue
                    check = (set(sites) | {x}) if failed is None else failed
                    failed = {b for b in check if b == x or
                              not win_three({e for e in raw if not (e & idx.get(b, 0))})}
                    if not failed:
                        winners.append(c)
                        break
            if winners:
                outcomes[along, rise] = winners
    assert classifications == 373 and outcomes == {(1, 1): [1]}
    print('Oblique five-turn classes', classifications, 'winning heights', outcomes)


def diagonal_holes():
    origin = (0, 0)
    for missing in (-1, 0, 1, 2):
        blocker = (1, 1) if missing <= 0 else (-1, -1)

        def old(v):
            return v[1] - v[0] == 1 and v[1] != missing

        def live(new):
            stones = {origin, new}
            copies = touching_one(origin) if new is None else touching_one(origin) | touching_one(new)
            residuals = {frozenset(v for v in e if v not in stones and not old(v)) for e in copies}
            return {e for e in residuals if len(e) <= 3}

        # A distant second stone cannot help once the first region is unthreatening.
        assert not first_player_three(live(None), blocker)
        for z in ((r, c) for r in range(-8, 9) for c in range(-8, 9)):
            if z not in (origin, blocker) and not old(z):
                assert not win_three(masks(e for e in live(z) if blocker not in e))
    print('Single-hole diagonal defenses passed')


def diagonal_blockers(full):
    """Preliminary blocks defeating the fixed first Maker move at the origin."""
    origin = (0, 0)

    def old(v):
        return v[1] - v[0] == 1 and (full or -1 <= v[1] <= 2)

    def live(new):
        copies = touching_one(origin) if new is None else touching_one(origin) | touching_one(new)
        stones = {origin, new}
        residuals = {frozenset(v for v in e if v not in stones and not old(v)) for e in copies}
        return {e for e in residuals if len(e) <= 3}

    single = live(None)
    probes = set().union(*single)
    children = []
    for z in ((r, c) for r in range(-8, 9) for c in range(-8, 9)):
        if z == origin or old(z):
            continue
        edges = live(z)
        idx = {v: 1 << i for i, v in enumerate(sorted(set().union(*edges)))}
        raw = frozenset(sum(idx[v] for v in e) for e in edges)
        if win_three(raw):
            children.append((z, idx, raw))
            probes.add(z)
            probes.update(idx)

    @cache
    def survives(raw, marked):
        return win_three({e for e in raw if not e & marked})

    lost = {origin}
    for prior in probes:
        if old(prior):
            continue
        failed = None
        residual = {e for e in single if prior not in e}
        if full and first_player_three(residual):
            failed = {b for b in set().union(*residual) if not first_player_three(residual, b)}
        for z, idx, raw in children:
            base = idx.get(prior, 0)
            if z == prior or not survives(raw, base):
                continue
            check = (set(idx) | {z}) if failed is None else failed
            failed = {b for b in check if b == z or not survives(raw, base | idx.get(b, 0))}
            if not failed:
                break
        if failed is None or failed:
            lost.add(prior)
    return lost


def diagonal_profile():
    expected = {(-3, -1), (-2, 0), (-1, -1), (-1, 1), (0, -1),
                (0, 0), (0, 2), (1, 0), (1, 1), (1, 3)}
    assert diagonal_blockers(full=False) == diagonal_blockers(full=True) == expected
    cartesian = {(c + 1, r + 2) for r, c in expected}
    assert cartesian & {(y, x) for x, y in cartesian} == {
        (0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2)}
    print('Bare and full diagonal have identical first-move blocker profiles')


def oblique_deletions(path):
    patterns = set()
    for line in Path(path).read_text().splitlines():
        if not line.startswith('W '):
            continue
        cells = [(v % 128, v // 128) for v in map(int, line.split()[1:])]
        for removed in cells:
            rest = [p for p in cells if p != removed]
            (a, b), (c, d) = rest[:2]
            dx, dy = c - a, d - b
            if not dx * dy or any((x - a)*dy != (y - b)*dx for x, y in rest):
                continue
            g = gcd(abs(dx), abs(dy))
            axis = sorted(x for x, _ in rest)
            q = tuple((x - axis[0]) // (abs(dx) // g) for x in axis)
            q = min(q, tuple(q[-1] - x for x in reversed(q)))
            patterns.add((tuple(sorted((abs(dx) // g, abs(dy) // g))), q))
    return patterns


def six_from_four(path):
    patterns = oblique_deletions(path)
    assert patterns == {((1, 1), (0, 1, 2, 3)), ((1, 1), (0, 1, 3, 4))}
    print('Four oblique old stones, six moves', sorted(patterns))


def diagonal_words():
    avoiding = []
    rows = []
    for n in range(9):
        counts, fixed = [0]*3, [0]*3
        for word in range(1 << n):
            runs = [i for i in range(n - 3) if (word >> i) & 15 == 15]
            score = 0 if not runs else 1 + (runs[-1] - runs[0] >= 3)
            counts[score] += 1
            bits = [(word >> i) & 1 for i in range(n)]
            fixed[score] += bits == bits[::-1]
        avoiding.append(counts[0])
        m = n//2
        if m >= 2:
            assert fixed[0] == avoiding[m-1] + avoiding[m-2] + (avoiding[m] if n%2 else 0)
        orbits = [(v+w)//2 for v, w in zip(counts, fixed)]
        rows.append((counts, fixed, orbits))
    assert [rows[n][0] for n in (6,7,8)] == [[56,8,0],[108,19,1],[208,45,3]]
    assert [sum(rows[n][2]) for n in (1,2,3,6)] == [2,3,6,36]
    assert rows[5][2][0] == 18 and rows[7][2][0] == 61 and rows[8][1][0] == 12
    for n in (5,6,7,8):
        print(n, 'diagonal bits: score counts / palindrome counts / reflection orbits', rows[n])
    six_forks = [q for q in forks() if len(q) == 6]
    spans = Counter(max(max(Counter(x + s*y for x, y in q).values()) for s in (-1, 1))
                    for q in six_forks)
    assert spans == {2: 19}
    print('Maximum diagonal incidence among six-stone forks', dict(spans))


def odd_cycles():
    trace = [4, 1, 3, 7]
    for n in range(4, 20):
        trace.append(sum(trace[-4:]))
    results = {}
    for p in [5, 7, 11, 13, 17, 19]:
        # Independently root a cyclic word at one of its k zero sites.
        coeff = [1] + [0]*p
        labelled = 0
        for k in range(1, p+1):
            coeff = [sum(coeff[max(0,i-3):i+1]) for i in range(p+1)]
            num = p*coeff[p-k]
            assert num % k == 0
            labelled += num//k
        assert labelled == trace[p]
        m = p//2
        fixed = 0
        for mask in range(1 << (m+1)):
            half = f'{mask:0{m+1}b}'
            word = half + half[:0:-1]
            fixed += '1111' not in (word + word[:3])
        necklaces = (labelled + p - 1)//p
        bracelets = (labelled + p - 1 + p*fixed)//(2*p)
        results[p] = (labelled, fixed, necklaces, bracelets)
    assert results[19] == (260111, 565, 13691, 7128)
    print('Period 19 labelled, reflection-fixed, necklaces, bracelets', results[19])


def bit_edits():
    def score(w, n):
        starts = [i for i in range(n - 3) if (w >> i) & 15 == 15]
        return 0 if not starts else 1 + (starts[-1] - starts[0] >= 3)

    urgent, jumps = [], []
    for n in range(14):
        urgent.append(sum(score(w,n) == 1 for w in range(1 << n)))
        pairs = Counter()
        for w in range(1 << n):
            before = score(w,n)
            for i in range(n):
                if not w & (1 << i):
                    after = score(w | (1 << i), n)
                    pairs[before, after] += 1
                    if before == 0 and after == 2:
                        assert i >= 3 and ((w >> (i-3)) & 127) == 119  # 1110111
        jumps.append(pairs[0,2])
        if n == 8:
            assert pairs[1,2] == 18
    assert all(urgent[n] == sum(jumps[n+1:n+4]) for n in range(11))
    assert jumps[8:11] == [2,5,12]
    print('Urgent length seven by run length six, five, four', jumps[8:11])


if __name__ == '__main__':
    oblique_lines()
    line_five()
    diagonal_holes()
    diagonal_profile()
    diagonal_words()
    odd_cycles()
    bit_edits()
    if len(sys.argv) >= 2:
        horizontal_lines(sys.argv[1])
    if len(sys.argv) >= 3:
        six_from_four(sys.argv[2])
    if len(sys.argv) >= 4:
        patterns = oblique_deletions(sys.argv[3])
        assert patterns == {((1, 1), (0, 1, 2)), ((1, 1), (0, 1, 3)), ((1, 2), (0, 1, 2))}
        print('Three oblique old stones, seven moves', sorted(patterns))
