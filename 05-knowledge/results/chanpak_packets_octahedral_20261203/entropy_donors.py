"""Find exact labelled cut-table fibres and predict the four physical donor edits."""
import csv
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'chanpak_absolute_entropy_27_31_33'))
from geometry_check import cut_entropy
from tail_targets import profiles, tournament

PAIRS = list(combinations(range(8), 2))
TRIPLES = list(combinations(range(8), 3))
SUBSETS = [sum(1 << i for i in triple) for triple in TRIPLES]
AT_SITE = [[j for j, triple in enumerate(TRIPLES) if i in triple] for i in range(8)]
FULL = (1 << 28) - 1
ARCHIVE = HERE.parent / 'a000568_intransitivity_families_20261026/data/classes_n8.tsv'
# upper mask, named donor mark, target, drop, receiver profile, intended edge,
# calibrated size-at-most-two hostile with its resulting height at that edge.
CASES = [
    (72097923, 3, 211, 4, (1,1,1), (0,2), 176431235, 219),
    (72089606, 7, 421, 2, (3,3,1), (0,2), 196337534, 1429),
    (176178065, 6, 421, 4, (1,1,1), (1,3), 83903377, 379),
    (54804616, 7, 2947, 4, (9,25,1), (3,4), 55853192, 3279)
]


def observe(board):
    return tuple(cut_entropy(board, subset) for subset in SUBSETS)


def colors(table):
    return [tuple(sorted(table[j] for j in incident)) for incident in AT_SITE]


def relabelled_masks(board, actual, expected, source_colors, target_colors):
    sources, targets = defaultdict(list), defaultdict(list)
    for i, color in enumerate(source_colors):
        sources[color].append(i)
    for i, color in enumerate(target_colors):
        targets[color].append(i)
    wanted = dict(zip(SUBSETS, expected))
    for images in product(*(permutations(targets[c]) for c in sources)):
        perm = [0]*8
        for block, image in zip(sources.values(), images):
            for i, j in zip(block, image):
                perm[i] = j
        if any(wanted[(1<<perm[a]) | (1<<perm[b]) | (1<<perm[c])] != before
               for (a,b,c), before in zip(TRIPLES, actual)):
            continue
        inverse = [perm.index(i) for i in range(8)]
        yield sum(1<<k for k,(a,b) in enumerate(PAIRS)
                  if board[inverse[b]] >> inverse[a] & 1)


def census():
    tables = [observe(tournament(8, item[0])) for item in CASES]
    target_colors = [colors(table) for table in tables]
    signatures = [sorted(col) for col in target_colors]
    fibres = [set() for _ in CASES]
    screened = [0 for _ in CASES]
    classes = 0
    with ARCHIVE.open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            classes += 1
            board = tournament(8, int(row['key']))
            table = observe(board)
            source = colors(table)
            signature = sorted(source)
            for j, expected in enumerate(signatures):
                if signature == expected:
                    screened[j] += 1
                    fibres[j].update(relabelled_masks(board,table,tables[j],source,target_colors[j]))
    assert classes == 6880 and screened == [2]*4
    for fibre, item in zip(fibres, CASES):
        root = item[0]
        assert fibre == {root, root ^ FULL}
    return fibres


def landing(profile, receiver):
    a,b,e = profile
    h,r,s = receiver
    return a*h + b*r - e*s


def changes(mask, mark, receiver, target, gain):
    before = profiles(tournament(8,mask))[mark][:3]
    absolute = []
    balanced = []
    for k, pair in enumerate(PAIRS):
        profile = profiles(tournament(8,mask ^ (1<<k)))[mark][:3]
        if landing(profile,receiver) == target:
            absolute.append(pair)
        if profile[:2] == before[:2] and profile[2] == before[2]+gain:
            balanced.append(pair)
    return landing(before,receiver), absolute, balanced


def check():
    fibres = census()
    for item, fibre in zip(CASES, fibres):
        mask, mark, target, gain, receiver, intended, hostile, wrong = item
        source = tournament(8,mask)
        converse = tournament(8,mask ^ FULL)
        assert all(cut_entropy(source, s) == cut_entropy(converse, s) for s in range(256))
        observed_arc = mask & 1
        assert {m for m in fibre if m & 1 == observed_arc} == {mask}
        start, opts, balanced = changes(mask, mark, receiver, target, gain)
        assert start == target+gain and opts == balanced == [intended]
        reverse_start, opts, balanced = changes(mask ^ FULL, mark, receiver, target, gain)
        assert not opts and not balanced
        fake = tournament(8,hostile)
        assert (hostile & 1) == observed_arc
        assert all(cut_entropy(source,s) == cut_entropy(fake,s) for s in range(256) if s.bit_count()<=2)
        wrong_profile = profiles(tournament(8,hostile ^ (1 << PAIRS.index(intended))))[mark][:3]
        assert landing(wrong_profile,receiver) == wrong != target
        print(f'{mask}: 2 labelled masks from the 56 triple cuts. Pair {intended}, {start} to {target}. '
              f'Converse start {reverse_start}, no landing. Two-site hostile reaches {wrong}.')


if __name__ == '__main__':
    check()
