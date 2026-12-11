"""Cyclic Rule 90 stroboscopes and exact 8 by 8 chess-line observations."""
from itertools import combinations
from math import gcd


def rotate(word, shift, size):
    mask = (1 << size) - 1
    shift %= size
    return ((word << shift) | (word >> (size-shift))) & mask


def strobe(word, q):
    size = q*q+1
    for i in range(q.bit_length()-1):
        word = rotate(word, 1 << i, size) ^ rotate(word, -(1 << i), size)
    return word


def basis(words):
    pivots = {}
    for word in words:
        while word:
            pivot = word.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = word
                break
            word ^= pivots[pivot]
    return pivots


def line_masks():
    groups = {}
    for r in range(8):
        for c in range(8):
            for family, index in enumerate((r, c, r-c, r+c)):
                key = family, index
                groups[key] = groups.get(key, 0) | (1 << (8*r+c))
    return list(groups.values())


def board_observations():
    masks = line_masks()
    frames = []
    for _ in range(9):
        # Pull back to the data bits under the appended overall parity bit.
        all_data = (1 << 64)-1
        frames.append([((mask & all_data) ^ (all_data if mask >> 64 else 0))
                       for mask in masks])
        masks = [strobe(mask,8) for mask in masks]
    def frame_rank(times):
        return len(basis(m for t in times for m in frames[t]))
    print('first k frame ranks', [frame_rank(range(k)) for k in range(1,10)])
    print('two-frame ranks by positive gap 1..8', [frame_rank((0,t)) for t in range(1,9)])
    stat = {}
    for k in range(1,10):
        ranks = [frame_rank(times) for times in combinations(range(9), k)]
        stat[k] = min(ranks), max(ranks), ranks.count(64)
    print('k: (least rank, largest rank, complete choices)',stat)


def period_check(q):
    n = q*q+1
    initial = [(1 << i) ^ (1 << (n-1)) for i in range(n-1)]
    trial = initial
    for t in range(1,q+2):
        trial = list(map(lambda x: strobe(x,q), trial))
        fixed_dimension = n-1-len(basis(x ^ y for x,y in zip(trial,initial)))
        assert fixed_dimension == q*(gcd(t,q+1)-1)
    assert trial == initial
    print('all fixed subspaces checked at q =',q)


if __name__ == '__main__':
    for q in (2,4,8,16):
        period_check(q)
    board_observations()
