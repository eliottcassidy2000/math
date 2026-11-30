"""Enumerate receiver contacts by marked path/cyclic cut polynomials."""

from itertools import permutations
from math import comb


def spectra(rows, edge=None, cyclic=False, masks=None):
    n = len(rows)
    all_bits = (1 << n) - 1
    coeff = [[0] * (n + 2) for _ in range(1 << n)]
    if edge is None:
        first_block = (0,)
        free = [(i,) for i in range(1 if cyclic else 0, n)]
    else:
        first_block = edge
        free = [(i,) for i in range(n) if i not in edge]
        if not cyclic:
            free.append(edge)
    for ordering in permutations(free):
        blocks = (first_block,) + ordering if cyclic else ordering
        gaps = [(a[-1], b[0]) for a, b in zip(blocks, blocks[1:])]
        if cyclic:
            gaps.append((blocks[-1][-1], blocks[0][0]))
        missing = [(a, b) for a, b in gaps if b not in rows[a]]
        required_out = sum(1 << b for _, b in missing)
        required_in = sum(1 << a for a, _ in missing)
        if required_out & required_in:
            continue
        free_bits = all_bits ^ (required_out | required_in)
        optional = [(1 << a, 1 << b) for a, b in gaps if b in rows[a]]
        sub = free_bits
        while True:
            mask = sub | required_out
            if masks is None or mask in masks:
                choices = sum(1 for a, b in optional if not mask & a and mask & b)
                if not cyclic:
                    choices += (mask >> blocks[0][0]) & 1
                    choices += 1 - ((mask >> blocks[-1][-1]) & 1)
                for i in range(choices + 1):
                    coeff[mask][len(missing) + i] += comb(choices, i)
            if not sub:
                break
            sub = (sub - 1) & free_bits
    return coeff


def trimmed(v):
    v = list(v)
    while v and not v[-1]:
        v.pop()
    return tuple(v)


def small_search(n):
    """Find mixed strong receivers preserving the labelled cycles at all widths."""
    edge = (0, 1)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) != edge]
    winners = {}
    for code in range(1 << len(pairs)):
        rows = [set() for _ in range(n)]
        rows[0].add(1)
        for bit, (i, j) in enumerate(pairs):
            a, b = (j, i) if code & (1 << bit) else (i, j)
            rows[a].add(b)
        other = [row.copy() for row in rows]
        other[0].remove(1)
        other[1].add(0)
        left = spectra(rows, edge)
        right = spectra(other, edge[::-1])
        gain = right[0][0] - left[0][0]
        if abs(gain) != 2:
            continue
        rays = {q for q in range(1, (1 << n) - 1)
                if trimmed(r-l for l, r in zip(left[q][1:], right[q][1:])) in ((2,), (-2,))}
        if not rays:
            continue
        c_left = spectra(rows, edge, cyclic=True, masks=rays)
        c_right = spectra(other, edge[::-1], cyclic=True, masks=rays)
        safe = {q for q in rays if not any(c_left[q][1:]) and not any(c_right[q][1:])}
        if not safe:
            continue
        common = spectra(rows, cyclic=True, masks=safe)
        growing = {q for q in safe if common[q][1]}
        if not growing:
            continue
        h = spectra(rows, masks=growing)
        for q in sorted(growing):
            hp = list(trimmed(h[q][1:]))
            if len(hp) < 2:
                continue
            hp[0] += min(0, right[q][1] - left[q][1])
            key = (tuple(hp), trimmed(common[q][1:]))
            winners.setdefault(key, (code, q))
    print('all small growing profiles', n, len(winners))
    for key, source in sorted(winners.items()):
        print('  ', key, source)
    return winners


def joint(rows, contacts, edge=None, cyclic=False):
    """Bivariate cut polynomial. The first growing port beats the second."""
    n = len(rows)
    old = [x for x in range(n) if edge is None or x not in edge]
    blocks = [(x,) for x in old] + ([edge] if edge else [])
    if cyclic:
        first = blocks[0]
        orders = ((first,) + tail for tail in permutations(blocks[1:]))
    else:
        orders = permutations(blocks)
    choices = ((), (n,), (n+1,), (n, n+1))
    expanded = [r.copy() for r in rows] + [set(), set()]
    for y, q in enumerate(contacts, n):
        for x in range(n):
            if q & (1 << x):
                expanded[y].add(x)
            else:
                expanded[x].add(y)
    expanded[n].add(n+1)
    total = {}
    for order in orders:
        gaps = [(a[-1], b[0]) for a,b in zip(order,order[1:])]
        if cyclic:
            gaps.append((order[-1][-1], order[0][0]))
        else:
            gaps.extend([(None, order[0][0]), (order[-1][-1], None)])
        poly = {(0, 0): 1}
        for start, end in gaps:
            nxt = {}
            for seq in choices:
                interval = (() if start is None else (start,)) + seq + (() if end is None else (end,))
                if not all(b in expanded[a] for a,b in zip(interval,interval[1:])):
                    continue
                for (s,t), v in poly.items():
                    key = (s + (n in seq), t + (n+1 in seq))
                    nxt[key] = nxt.get(key, 0) + v
            poly = nxt
            if not poly:
                break
        for (s,t), v in poly.items():
            if s and t:
                total[s,t] = total.get((s,t), 0) + v
    return total


def row_edit(rows, a, b):
    changed = [row.copy() for row in rows]
    changed[a].remove(b)
    changed[b].add(a)
    return changed


def profile(word, n):
    from itertools import combinations
    pred = [0] * n
    for (a,b), bit in zip(combinations(range(n),2), word):
        if bit == '0':
            a,b = b,a
        pred[b] |= 1 << a
    dp = [[0]*n for _ in range(1 << n)]
    for v in range(n):
        dp[1 << v][v] = 1
    for mask in range(1, 1 << n):
        for v in range(n):
            if mask == 1 << v or not (mask >> v) & 1:
                continue
            sub = mask ^ (1 << v)
            dp[mask][v] = sum(dp[sub][u] for u in range(n) if (sub & pred[v]) >> u & 1)
    heights = list(map(sum, dp))
    full = (1 << n) - 1
    return heights[full], sum(heights[m] * heights[full ^ m] for m in range(1, full))


def report():
    rows = [{1,2}, {3,4}, {1,3,4}, {0,4}, {0}]
    low = row_edit(rows, 0, 1)
    high = row_edit(rows, 2, 3)
    both = row_edit(low, 2, 3)
    for name, branch in [('middle', rows), ('low', low), ('high', high), ('both', both)]:
        q = 19
        h = trimmed(spectra(branch, masks={q})[q][1:])
        c = trimmed(spectra(branch, cyclic=True, masks={q})[q][1:])
        marked = []
        for a,b in [(0,1), (2,3)]:
            e = (a,b) if b in branch[a] else (b,a)
            marked.append(trimmed(spectra(branch, e, True, {q})[q][1:]))
        print(name, h, c, 'marked cycle profiles', marked)
    for name, branch, edge in [('middle', rows, (0,1)), ('low', low, (1,0))]:
        contacts = (26,16)
        print(name, 'two ports', sorted(joint(branch,contacts).items()),
              'cycles', joint(branch,contacts,cyclic=True),
              'marked cycles', joint(branch,contacts,edge,True))
    a,b = profile('111001111111100111110',7)
    c,d = profile('1101111111',5)
    e = (a-b)*c+a*d
    m = 38*a*c+21*b*c+14*a*d+8*b*d
    print('profiles', (a,b), (c,d), 'midpoint',m, 'half-gain',e, 'cycles', a*c)
    assert ((a,b,c,d),m,e,a*c) == ((91,1074,5,54),662824,-1,455)
    for n in (3,4,5):
        small_search(n)


if __name__ == '__main__':
    report()
