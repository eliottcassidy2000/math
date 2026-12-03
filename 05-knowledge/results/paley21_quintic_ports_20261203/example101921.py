"""Five prescribed path counts and the six-flip marked repair for 101921."""
from itertools import combinations, permutations
from math import comb, isqrt
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RESULTS / "prime_transport_fifth_repair_20261203"))

from repair_family import (delta_edges, dual, flip, hamilton_count, indices, join, prime,
                           ranked_suffix, require, rooted_fives, rooted_profile)
from abc_crossings import fib_test

# A board word lists the arcs on lexicographically increasing label pairs.
# Bit one points from the smaller label toward the larger. The right board is
# recorded before dualization. The roots are in the original word's labels.
COMMON_LEFT = (0, "1100011110110111111101101110")
STAGES = [
    (101919, (1, "1110000111111111111111111111"), (4, "1100011111111111111111100111")),
    (101921, COMMON_LEFT, (3, "1111011111111111111111111111")),
    (713433, (1, "1111001111111111111111111110"), (4, "1110000111011111001111111111")),
    (713435, COMMON_LEFT, (6, "1101100110111111111010101111")),
    (713447, COMMON_LEFT, (5, "1101110111101110111101111111")),
]
ROWS = ((2,3,21,28,65), (2,4,34,49,53), (2,33,80,81,102),
        (3,52,57,91,102), (4,52,57,91,102))
FINAL_RIGHT_MAP = [0,6,1,2,5,7,4,3]


def decode(word):
    size = (1 + isqrt(1 + 8*len(word))) // 2
    require(comb(size,2) == len(word), "triangular word length")
    board = [0]*size
    for (i,j), bit in zip(combinations(range(size),2), word):
        source, target = (i,j) if bit == "1" else (j,i)
        board[source] |= 1 << target
    return board


def relabel(board, permutation):
    return [sum(((board[i] >> j) & 1) << k for k,j in enumerate(permutation))
            for i in permutation]


def main():
    require(prime(101921) and bool(fib_test(101921)), "true split prime")
    upper = []
    right_responses = []
    pentagons = []
    for stage, ((height, (left_root,left_word), (right_root,right_word)), row) in enumerate(zip(STAGES,ROWS)):
        left = decode(left_word)
        original = decode(right_word)
        right = relabel(original,[right_root] + [i for i in range(len(original)) if i != right_root])
        if stage == 4:
            right = relabel(right,FINAL_RIGHT_MAP)
        if stage in (3,4):
            containing = []
            for length in (2,3,4):
                walks = ((0,) + middle for middle in permutations(range(1,len(right)),length-1))
                containing.append(sum(2 in walk and all(right[x] >> y & 1 for x,y in zip(walk,walk[1:]))
                                      for walk in walks))
            right_responses.append((rooted_fives(right,2),tuple(containing),left[left_root].bit_count()))
        h,r,e = rooted_profile(left,left_root)
        H,R,E = rooted_profile(right,0)
        core = flip(join(left,dual(right)),left_root,len(left))
        require(height == h*H+r*R-e*E == hamilton_count(core), "joined and directly counted height")
        upper_stage = stage >= 2
        suffix_ranks = row[:4] if upper_stage else row
        host = ranked_suffix(core, 99 if upper_stage else 65, suffix_ranks)
        marks = tuple(len(core)+k for k in range(len(suffix_ranks))) + ((10,) if upper_stage else ())
        require(indices(host,marks) == row, "same physical row holders")
        require(2*sum(comb(j+1,3) for j in row)+1 == height, "five positive Pollock rows")
        if upper_stage:
            upper.append(host)
            pentagons.append(rooted_fives(core,10))
        print(height, (h,r,e), (H,R,E), row, "host",len(host))
    require(right_responses == [(35,(0,2,10),4),(42,(0,1,8),4)], "pentagon transfer response")
    edges = delta_edges(upper[-2],upper[-1])
    require(len(edges) == 6 and pentagons[-2:] == [53,54], "six flips and unit pentagon")
    print("Upper marked pentagons:", pentagons, "Final physical flip arcs:", edges)


if __name__ == "__main__":
    main()
