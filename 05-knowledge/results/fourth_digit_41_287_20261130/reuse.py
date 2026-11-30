"""Audit the two fixed terminal comparisons, labelled core edits and raw heights."""
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'h25_children_f1_hecke_20261130'))
from children import PORTS, gap, gap_set, height


def entries(filename):
    return [line.split() for line in (HERE / filename).read_text().splitlines()
            if line.strip() and not line.startswith('#')]


def decode(n, word):
    edges = list(combinations(range(n), 2))
    if len(edges) != len(word) or set(word) - {'0', '1'}:
        raise ValueError('invalid tournament word')
    rows = [0] * n
    for (i, j), bit in zip(edges, word):
        u, v = (i, j) if bit == '1' else (j, i)
        rows[u] |= 1 << v
    return tuple(rows)


def reindex(rows, labels):
    return tuple(sum(1 << j for j, v in enumerate(labels) if rows[u] & (1 << v))
                 for u in labels)


def normalized(rows, i, j, sinks, labels):
    sources = 14 - len(rows) - sinks
    assert sources >= 0 and sinks >= 0
    out = list(rows)
    for k in range(sources):
        out.append((1 << len(out)) - 1)
    for k in range(sinks):
        out = [x | (1 << len(out)) for x in out] + [0]
    if out[j] & (1 << i):
        i, j = j, i
    first = [i, j] + [v for v in range(14) if v not in (i, j)]
    assert labels[:2] == [0, 1] and sorted(labels) == list(range(14))
    return reindex(reindex(out, first), labels)


def check_raw(rows, pair, b, response):
    h1 = height(gap_set(rows, pair, 1))
    h2 = height(gap_set(rows, pair, 2))
    assert (h1, h2) == (b + 2*response, b + 4*response)


def distance(rows, other):
    return sum(((x ^ y) & ((1 << i)-1)).bit_count()
               for i, (x, y) in enumerate(zip(rows, other)))


def check_entrance(mult, new):
    # Entries give the previous board's labels in the common library labelling.
    if mult == 1:
        row, root, _, _ = PORTS[0]
        spacers = 8
        labels = (4,9,7,3,10,6,8,11,12,13,5,2,1,0,14)
        flips = {(0,11),(0,13),(1,3),(1,14),(2,3),(3,13),(4,5),(5,10)}
    else:
        row, root, _, _ = PORTS[2]
        spacers = 6
        labels = (0,2,5,3,7,4,6,1,8,9,10,11,12,13,14)
        flips = {(0,2),(0,4),(0,6),(0,9),(1,4),(1,7),(1,14),(3,7),(7,9)}
    old = reindex(gap(row, root, spacers), labels)
    assert height(old) == mult*8729 and labels[0] == root and labels[14] == 14
    assert old[14] == 1 and new[14] == 3 and old[0] & new[0] & 2
    assert {(i,j) for i,j in combinations(range(15), 2)
            if (old[i] ^ new[i]) & (1 << j)} == flips


def check_library():
    label_data = {(int(a), int(m)): (int(cost), [int(k, 16) for k in perm])
                  for a, m, cost, perm in entries('reuse_labels.txt')}
    nodes = {}
    peaks = {}
    for row in entries('two_mark_rows.txt') + entries('sixth_rows.txt'):
        a, mult, n, i, j, response = map(int, row[:6])
        assert 0 <= i < j < n and (a, mult) not in nodes
        rows = decode(n, row[-1])
        check_raw(rows, (1 << i) | (1 << j), a*mult, response)
        ratio, remainder = divmod(17408*mult, response)
        assert remainder == 0 and ratio > 0 and ratio & (ratio-1) == 0
        cost, labels = label_data[a, mult]
        core = normalized(rows, i, j, ratio.bit_length()-1, labels)
        assert core[0] & 2
        nodes[a, mult] = core
    assert set(nodes) == set(label_data) == {(a, m) for a in range(25,152,2) for m in (1,7)}
    for mult in (1, 7):
        root = nodes[25, mult]
        new = gap_set(root, 3, 0)
        assert height(new) == 17433*mult
        check_entrance(mult, new)
    for (a, mult), core in nodes.items():
        parent = 25 + 2*((a-25)//4)
        cost = distance(core, nodes[parent, mult])
        assert cost == label_data[a, mult][0]
        for depth in (4, 5, 6):
            if a < 25 + (2 << depth):
                key = (depth, mult)
                peaks[key] = max(peaks.get(key, 0), cost)
    print('128 exact two-mark rows. Maximum internal flips by (depth, multiplier):', peaks)


def check_fork():
    for n, mult, response, masks, costs in [
        (9, 1, 544, (12312544265,12346631489,12849816641), (6,6)),
        (10, 7, 3808, (34080293884161,34080289036545,33809914368417), (4,7)),
    ]:
        cores = [decode(n, f'{mask:0{n*(n-1)//2}b}'[::-1]) for mask in masks]
        assert all(c[0] & 2 for c in cores)
        for a, c in zip((33, 41, 43), cores):
            check_raw(c, 3, a*mult, response)
        assert tuple(distance(cores[0], c) for c in cores[1:]) == costs
    print('Small 33/231 fork checked from full Hamilton paths at both widths.')


if __name__ == '__main__':
    check_fork()
    check_library()
