"""Exact color-order comparisons in the converse-merged line metagraph.

IDs through seven follow the October 20 atlas. At eight they are the stored
Session 67 minimum masks. Loops contribute two flags at their owner.
"""
import csv
import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1]
ATLAS = RESULTS / 'merged_metagraph_black_quotient_bridges_20261020'
LARGE = RESULTS / 'session67_metagraph_enumeration_information_20261026/session67-root/output'


def ledger(n):
    if n < 8:
        data = json.loads((ATLAS / f'census_n{n}.json').read_text())
        mass = {r['node']: r['mass'] for r in data['nodes']}
        blue_edges = data['blue_edges']
        black_edges = data['paired_black_edges']
    else:
        assert n == 8
        mass = Counter()
        with (LARGE / 'nodes_8.tsv').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                mass[int(row['merged_representative'])] += int(row['tilings_tc'])
        blue_edges, black_edges = [], []
        with gzip.open(LARGE / 'lines_8.tsv.gz', 'rt') as f:
            for u, v, blue, count in rows(f):
                if blue:
                    blue_edges.append((u, v, count))
                else:
                    assert count % 2 == 0
                    black_edges.append((u, v, count // 2))
    matrices = []
    for edges in (blue_edges, black_edges):
        matrix = {u: Counter() for u in mass}
        for u, v, count in edges:
            matrix[u][v] += count
            matrix[v][u] += count
        matrices.append(matrix)
    blue, black = matrices
    assert all(sum(blue[u].values()) + 2 * sum(black[u].values()) == m
               for u, m in mass.items())
    return mass, blue, black


def rows(f):
    reader = csv.reader(f, delimiter='\t')
    next(reader)
    for row in reader:
        yield map(int, row)


def comparison(word, mass, blue, black, normalized=True):
    """Return skew entries on mixed owners. Positive entries point outwards."""
    mixed = sorted(u for u in mass if blue[u] and black[u])
    mixed_set = set(mixed)
    matrices = {'B': blue, 'K': black}
    forward = {}
    for u in mixed:
        counts = {u: 1}
        for i, letter in enumerate(word):
            nxt = Counter()
            for w, c in counts.items():
                weight = Fraction(c, mass[w]) if normalized and i else c
                for v, k in matrices[letter][w].items():
                    if i == len(word) - 1 and v not in mixed_set:
                        continue
                    nxt[v] += weight * k
            counts = nxt
        forward[u] = counts
    margins = {u: Counter() for u in mixed}
    for u, v in combinations(mixed, 2):
        val = forward[u][v] - forward[v][u]
        if val > 0:
            margins[u][v] = val
        if val < 0:
            margins[v][u] = -val
    return margins


def directed_triangles(margins):
    for u, row in margins.items():
        for v in row:
            if u < v:
                for w in margins[v]:
                    if w > u and u in margins[w]:
                        yield u, v, w


def is_direct(triangle, blue, black):
    u, v, w = triangle
    return all(y in blue[x] or y in black[x] for x, y in ((u,v),(v,w),(w,u)))


def small_cycles(margins):
    """Enumerate simple cycles once, starting at their least ID. Small graphs only."""
    def extend(path):
        for v in margins[path[-1]]:
            if v == path[0]:
                yield tuple(path)
            elif v > path[0] and v not in path:
                yield from extend(path + [v])
    for u in margins:
        yield from extend([u])


def closure_arrows(n, owners):
    """Retain one representative of each reflection pair, pointing open to closed."""
    data = json.loads((ATLAS / f'census_n{n}.json').read_text())
    apex = data['tiles'].index([n, 1])
    full = (1 << data['m']) - 1
    perm = data['reflection_permutation']
    arrows = []
    for t, u in enumerate(data['pi']):
        v = data['pi'][full ^ t]
        if t >> apex & 1 or u not in owners or v not in owners:
            continue
        image = sum(((t >> i) & 1) << j for i, j in enumerate(perm))
        if t <= image:
            arrows.append((u, v, 'B' if t == image else 'K'))
    return sorted(arrows)


def main():
    for n in range(3, 9):
        mass, blue, black = ledger(n)
        stats = []
        for norm in (False, True):
            margins = comparison('BK', mass, blue, black, norm)
            triangles = list(directed_triangles(margins))
            stats.append((len(triangles), sum(is_direct(t, blue, black) for t in triangles)))
        print(n, 'raw and owner-resampled BK (all, directly adjacent):', stats)
        if n == 5:
            print('five-site margins', [margins[u][v] for u,v in [(1,3),(3,6),(6,1)]])
            assert stats == [(0,0),(1,1)]
        if n == 6:
            arrows = closure_arrows(n, {1,17,23,24})
            assert arrows == [(1,24,'B'),(17,23,'B'),(17,24,'B'),(23,1,'B'),(24,23,'B')]
            print('six-site shared edge and closure arrows', arrows)
            print('six-site BK cycles', sorted(small_cycles(margins)))
            for word in ('BBK', 'BKK'):
                margins = comparison(word, mass, blue, black)
                triangles = list(directed_triangles(margins))
                direct = [t for t in triangles if is_direct(t, blue, black)]
                print(word, 'triangles', len(triangles), 'direct', direct)
                if word == 'BKK':
                    print('examples', [(t, [margins[u][t[(i+1)%3]] for i,u in enumerate(t)])
                                       for t in (direct or triangles)[:2]])
            assert stats == [(0,0),(0,0)]


if __name__ == '__main__':
    main()
