"""Enumerate ordered-port rectangles and exercise their literal chord complements."""
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1]
ATLAS = RESULTS / 'merged_metagraph_black_quotient_bridges_20261020'
sys.path.insert(0, str(ATLAS))
from census import reflection, schema, tournament


def oriented_code(adj, first, last):
    """Canonical upper-arc code with endpoints fixed in the two outside positions."""
    interior = set(range(len(adj))) - {first, last}
    codes = []
    for body in itertools.permutations(interior):
        word = (first, *body, last)
        code = 0
        for i, (a, b) in enumerate(itertools.combinations(word, 2)):
            code |= ((adj[a] >> b) & 1) << i
        codes.append(code)
    return min(codes)


def opposite_frame(block_sizes, masks):
    """Build an ordinal source along the displayed path and complement its chords."""
    order = sum(block_sizes)
    adj = [0] * order
    offset = 0
    for size, mask in zip(block_sizes, masks):
        later = (1 << order) - (1 << (offset + size))
        block = tournament(mask, size, schema(size)[0])
        for i, row in enumerate(block):
            adj[offset + i] = (row << offset) | later
        offset += size
    for i, j in itertools.combinations(range(order), 2):
        if j > i + 1:
            adj[i] ^= 1 << j
            adj[j] ^= 1 << i
    return adj


def check_band_decoding(n, mask, output_code):
    for guarded in (False, True):
        for slack in (0, 1, 3):
            sizes = [3]
            masks = [0]
            if guarded:
                sizes.append(7)
                masks.append((1 << len(schema(7)[0])) - 1)
            sizes.extend([1] * slack)
            masks.extend([0] * slack)
            body = len(sizes)
            sizes.extend([n, n])
            masks.extend([mask, mask])
            if guarded:
                sizes.append(7)
                masks.append((1 << len(schema(7)[0])) - 1)
            sizes.append(3)
            masks.append(1)
            adj = opposite_frame(sizes, masks)
            scores = [row.bit_count() for row in adj]
            offset = 0
            for block_index, size in enumerate(sizes):
                band = set(range(offset, offset + size))
                assert {i for i, s in enumerate(scores) if offset <= s < offset + size} == band
                if block_index in (body, body + 1):
                    previous = range(offset - sizes[block_index - 1], offset)
                    following = range(offset + size, offset + size + sizes[block_index + 1])
                    starts = [b for a in previous for b in band if adj[a] >> b & 1]
                    ends = [a for a in band for b in following if adj[a] >> b & 1]
                    assert starts == [offset] and ends == [offset + size - 1]
                    restricted = [(adj[i] >> offset) & ((1 << size) - 1) for i in sorted(band)]
                    assert oriented_code(restricted, 0, size - 1) == output_code
                if size == 7:
                    assert all(offset < scores[i] < offset + 6 for i in band)
                    internal = sorted((adj[i] & sum(1 << j for j in band)).bit_count() for i in band)
                    assert internal == list(range(7))
                offset += size


def inspect(n):
    data = json.loads((ATLAS / f'census_n{n}.json').read_text())
    tiles, sigma = schema(n)
    full = (1 << len(tiles)) - 1
    marks = [oriented_code(tournament(mask, n, tiles), 0, n - 1) for mask in range(full + 1)]
    rooted = defaultdict(set)
    weights = Counter()
    witness = {}
    colors = defaultdict(Counter)
    for mask in range(full + 1):
        source, target = data['class_by_mask'][mask], marks[full ^ mask]
        rooted[source].add(target)
        weights[source, target] += 1
        witness.setdefault((source, target), mask)
        mirror = reflection(mask, sigma)
        if mask <= mirror:
            left = data['pi'][mask]
            right = min(target, marks[full ^ mirror])
            colors[left, right]['blue' if mask == mirror else 'black'] += 1
    print(f'Order {n}, merged marked neighborhoods')
    for i, node in enumerate(data['nodes']):
        display = (n == 4 and node['mass'] == 5) or (n == 5 and node['mass'] in (11, 13))
        if display:
            print(i, node['mass'], [(v, dict(c)) for (u, v), c in sorted(colors.items()) if u == i])
    inverse = defaultdict(set)
    for u, neighbors in rooted.items():
        for v in neighbors:
            inverse[v].add(u)
    intersections = Counter()
    for family in inverse.values():
        for size in range(1, len(family) + 1):
            intersections.update(itertools.combinations(sorted(family), size))
    print('number of columns per source-family size, maximized over choices',
          [max(count for family, count in intersections.items() if len(family) == size)
           for size in range(1, max(map(len, inverse.values())) + 1)])
    print(f'Order {n}, largest oriented common neighborhoods of pairs and triples')
    all_classes = sorted(rooted)
    for size in (2, 3):
        winners = {}
        for family in itertools.combinations(all_classes, size):
            common = sorted(set.intersection(*(rooted[i] for i in family)))
            if common:
                heights = {data['classes'][i]['H'] for i in family}
                winners.setdefault((len(common), len(heights)), (family, common))
        if winners:
            family, columns = winners[max(winners)]
            print('classes', family, 'heights', [data['classes'][i]['H'] for i in family],
                  'columns', columns, 'masks', [[witness[i, j] for j in columns] for i in family])
    if n in (5, 6):
        family = (3, 7) if n == 5 else (17, 18, 26)
        columns = sorted(set.intersection(*(rooted[i] for i in family)))
        assert len(columns) == (2 if n == 5 else 6)
        print('multiplicity matrix', [[weights[row, col] for col in columns] for row in family])
        for row in family:
            for col in columns:
                check_band_decoding(n, witness[row, col], col)


if __name__ == '__main__':
    for order in (4, 5, 6):
        inspect(order)
