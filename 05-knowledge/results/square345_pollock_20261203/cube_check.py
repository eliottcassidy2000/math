"""Audit the complete right-flip cube and literal marked pentagon turnover."""

from itertools import permutations
from math import comb
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE / "paley21_quintic_ports_20261203"))
from ports_check import (MARKS, dual, flip, indices, join, prefixes, ranked_suffix,
                         require, right, rooted_profile, spine, spine_profile)

ARCS = ((4, 3), (6, 7), (7, 1))
PROFILES = ((343,343,103), (299,299,91), (103,103,103), (91,91,91),
            (563,617,103), (509,551,91), (377,377,103), (343,343,91))
PREFIXES = ((1,1,3,7), (1,1,3,8), (1,0,0,0), (1,0,0,0),
            (1,2,7,19), (1,2,7,20), (1,1,4,12), (1,1,4,12))


def cycle_set(board, mark):
    return {p for p in permutations([v for v in range(len(board)) if v!=mark],4)
            if all(board[u]>>v & 1 for u,v in zip((mark,)+p,p+(mark,)))}


def main():
    cores = []
    for mask in range(8):
        board = right(3)
        for i,(u,v) in enumerate(ARCS):
            if mask>>i & 1:
                board = flip(board,v,u)  # the input boards are duals
        require(rooted_profile(board,7)==PROFILES[mask], ("profile",mask))
        require(prefixes(board,7)==PREFIXES[mask], ("prefix",mask))
        cores.append(dual(board))
    require(cores[-1]==dual(right(4)), "literal terminal right board")
    for k, rows in MARKS.items():
        n = 10+k
        w, root = 7, n
        left = spine(470<<k,n)
        h,r,e = spine_profile(470<<k)
        calibrated = []
        endpoints = {}
        for mask, (part, (H,R,E)) in enumerate(zip(cores,PROFILES)):
            core = flip(join(left,part),root,len(left)+7)
            path_count = h*H+r*R-e*E
            if mask in (0,7):
                endpoints[mask] = cycle_set(core,w)
            for suffix_bit, row in enumerate(rows[3:]):
                cap = row[-1]-(k+12)
                host = ranked_suffix(core,cap,row[:-1])
                marks = tuple(len(core)+j for j in range(4))+(w,)
                marked_ranks = indices(host,marks)
                require(marked_ranks==row, "physical ranks")
                if path_count==1+2*sum(comb(j+1,3) for j in marked_ranks):
                    calibrated.append((mask,suffix_bit))
        require(calibrated==[(0,0),(7,1)], "only the two corners")
        before, after = endpoints[0],endpoints[7]
        cardinalities = len(before&after),len(before-after),len(after-before)
        require(cardinalities=={7:(515,17,18),11:(1057,21,22)}[k], "cycle census")
        print("k, calibrated states, surviving/lost/gained:",k,calibrated,cardinalities)


if __name__=="__main__":
    main()
