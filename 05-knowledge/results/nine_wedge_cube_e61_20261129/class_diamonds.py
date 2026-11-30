"""Project all nine-site physical gain-two moves to ordinary tournament isomorphism classes."""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from subprocess import check_output
import sys

PAIRS = tuple(combinations(range(9), 2))


def digraph6(word):
    bits = [0] * 84  # 81 adjacency bits and three padding bits
    for (i, j), direction in zip(PAIRS, word):
        if direction == '0':
            i, j = j, i
        bits[9*i + j] = 1
    return b'&H' + bytes(63 + sum(bit << (5-j) for j, bit in enumerate(bits[k:k+6]))
                           for k in range(0, len(bits), 6))


def toggle(word, i):
    return word[:i] + ('1' if word[i] == '0' else '0') + word[i+1:]


def analyze(path):
    edge_words, square_words = [], []
    words = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith(('U 9 ', 'S 9 ')):
            continue
        tag, _, h, word, *indices = line.split()
        first = toggle(word, int(indices[0]))
        if tag == 'U':
            record = (word, first)
            edge_words.append((int(h), *record))
        else:
            j = int(indices[1])
            record = (word, first, toggle(word, j), toggle(first, j))
            square_words.append(record)
        words.update(dict.fromkeys(record))
    payload = b'\n'.join(map(digraph6, words)) + b'\n'
    canonical = check_output(['labelg', '-q'], input=payload).splitlines()
    assert len(canonical) == len(words)
    label = dict(zip(words, canonical))

    up = defaultdict(set)
    heights = {}
    for h, a, b in edge_words:
        a, b = label[a], label[b]
        up[a].add(b)
        heights[a] = h
    represented, collapsed = set(), set()
    for record in square_words:
        a, b, c, d = map(label.get, record)
        if b == c:
            collapsed.add((a, b, d))
        else:
            represented.add((a, frozenset((b, c)), d))

    diamonds = set()
    triples = supported = 0
    for a, neighbors in list(up.items()):
        for b, c in combinations(neighbors, 2):
            diamonds.update((a, frozenset((b, c)), d) for d in up[b] & up[c])
        for b, c, d in combinations(neighbors, 3):
            triples += 1
            for second in product(up[b] & up[c], up[c] & up[d], up[d] & up[b]):
                supported += len(set(second)) == 3

    extra = Counter(heights[a] for a, _, _ in diamonds - represented)
    assert len(edge_words) == 23661 and sum(map(len, up.values())) == 23016
    assert (len(diamonds), len(represented), len(collapsed), triples, supported) == (80, 68, 8, 157, 0)
    assert extra == {27: 3, 151: 3, 331: 4, 2373: 1, 2445: 1}
    print('distinct class diamonds:', len(diamonds), 'physically realizable:', len(represented))
    print('class diamonds without a physical square, by bottom count:', sorted(extra.items()))
    print('distinct triples of upward neighbors:', triples, 'with distinct pairwise joins:', supported)


if __name__ == '__main__':
    analyze(sys.argv[1])
