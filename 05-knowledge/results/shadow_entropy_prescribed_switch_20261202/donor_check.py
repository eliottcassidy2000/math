"""Predict the physical arc on a six-return donor from cut ranks and a clock direction."""
import argparse
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "fermat_signed_collatz_triangle_probe_20261202"))
sys.path.insert(0, str(HERE.parent / "chanpak_absolute_entropy_27_31_33"))

from direct_check import PAIRS, has, heights, raw, return_board
from geometry_check import cut_entropy
from returns_check import positive_start, sample
from round_check import decode
from tail_targets import Kernel, endpoint_factor, extend, profiles, strong, switched

Q, Z = 65537, 61090
PORT = 3
READINGS = ((10, 3), (18, 4), (26, 2), (28, 3))
# target, physical right factor, receiver seed (root last), tail, independently expected H(W), R'_r(W)
CASES = (
    (65537, 102, (494,284,248,240,481,66,130,290,108), 0, 1003, 1812),
    (458759, 102, (678,956,1016,465,993,840,899,800,513,8), 0, 2917, 16362),
    (65537, 177, (174,412,504,112,481,194,131,8,233), 0, 1093, 1757),
    (458759, 177, (510,1004,824,368,994,448,388,524,640,105), 1, 7903, 11615),
)


def check(test, reason):
    if not test:
        raise ValueError(reason)


def as_rows(mask):
    return tuple(sum(1 << j for j in range(6) if i != j and has(mask,i,j)) for i in range(6))


def flip(rows, i, j):
    new = list(rows)
    new[i] ^= 1 << j
    new[j] ^= 1 << i
    return tuple(new)


def opposite(rows):
    full = (1 << len(rows)) - 1
    return tuple(row ^ full ^ (1 << i) for i, row in enumerate(rows))


def signature(rows):
    return profiles(rows)[PORT][:3]


def join_height(signature, right):
    a, b, e = signature
    h, r, s = right
    return a*h + b*r - e*s


def physical_cases(emit):
    x = positive_start(17, 55, Q, 3)
    upper = sample(x, 7, 6, Q)
    table = tuple(cut_entropy(upper, s) for s in range(64))
    oriented = decode(table)
    if not (oriented[0] & (1 << 2)):
        oriented = opposite(oriented)
    check(oriented == upper and upper == as_rows(return_board(3)), "calibrated cut decoder")
    check(all(table[s] == e for s, e in READINGS), "cut certificate")
    after = {pair: signature(flip(oriented, *pair)) for pair in PAIRS}
    lower = flip(oriented, 1, 2)
    check(lower == sample(positive_start(17, 55, Q, 4825), 7, 6, Q), "edited clock")
    check(signature(upper) == (23,24,8) and signature(lower) == (23,24,10), "balance")
    check(signature(opposite(upper)) == (23,75,1) and
          signature(opposite(lower)) == (23,87,1), "converse control")
    sigma = (4,1,2,5,0,3)
    check(all(i == j or bool((upper[i] >> j) & 1) != bool((lower[sigma[i]] >> sigma[j]) & 1)
              for i in range(6) for j in range(6)), "converse relabeling")
    check(profiles(upper)[5][4:6] == (24,10), "reflected port")
    k = Kernel(oriented, lower, PORT, 23, 24, 10, 2)
    check(endpoint_factor(k) == (27,4), "left factor")
    for target, s, seed, y, h, end in CASES:
        receiver = extend(seed, y)
        root = len(seed)-1
        data = profiles(receiver)[root]
        right = data[0], data[4], data[5]
        check(right == (h,end,s) and profiles(seed)[root][5] == s, "receiver counts")
        chosen = [pair for pair, sig in after.items() if join_height(sig,right) == target]
        check(chosen == [(1,2)], "target-first selection")
        check(join_height(signature(oriented),right) == target+2*s, "starting height")
        hosts = list(switched(seed, y, k))
        check(all(strong(t) for t in hosts) and flip(hosts[0], *chosen[0]) == hosts[1],
              "one arc between strong hosts")
        if emit:
            for t in hosts:
                print(*t)
        else:
            print(f"{target+2*s} -> {target}, factor 2*{s}, arc {chosen[0]}, {len(hosts[0])} vertices")
    for p in (9413,65537,458963,459113):
        check(all(p % d for d in range(2,isqrt(p)+1)), "trial-division prime")
    check(7*9413 == 65891 and 7*65537 == 458759, "crossed arithmetic types")


def read_certificate():
    reference = raw(return_board(3))
    H = heights()
    bad = set()
    compatible = []
    for mask in range(1 << 15):
        if not has(mask,0,2):
            continue
        good = False
        if H[mask] == 23:
            u = as_rows(mask)
            good = signature(u) == (23,24,8) and signature(flip(u,1,2)) == (23,24,10)
        table = raw(mask)
        if all(table[s-1] == e for s,e in READINGS):
            check(good, "incorrect four-cut certificate")
            compatible.append(mask)
        if not good:
            bad.add(sum(1 << j for j,(a,b) in enumerate(zip(reference,table)) if a != b))
    # A smaller certificate must hit every mask of changed readings.
    minimal = []
    for mask in sorted(bad,key=int.bit_count):
        if not any(s & mask == s for s in minimal):
            minimal.append(mask)
    for indices in combinations(range(31),3):
        test = sum(1 << i for i in indices)
        check(any(s & test == 0 for s in minimal), "three-query counterexample missing")
    print("with 0->2, four cuts suffice and three fail; matching masks", compatible)


def incident_witness(emit=False):
    """Map the optimal same-site edit certificate back to the 16 observation times."""
    clock = sample(positive_start(17, 11*15, Q, 2951), 7, 16, Q)
    labels = (8,3,9,11,4,15,1,10,5,6,14,0,13,2,12,7)
    q = 28672
    blocks = (0,)*11 + (1,)*3 + (2,)
    for i in range(15):
        for j in range(15):
            expected = (blocks[i] == blocks[j] and i < j) or (blocks[j]-blocks[i])%3 == 1
            check(bool((clock[labels[i]] >> labels[j]) & 1) == expected, "carousel deletion")
        check(((clock[labels[15]] >> labels[i]) & 1) == ((q >> i) & 1), "apex placement")
    arc_order = [11,15,1,14]
    if emit:
        print(*clock)
    for j in arc_order:
        clock = flip(clock,7,j)
        if emit:
            print(*clock)
    if not emit:
        print("four incident edits at observation 7, other endpoints", arc_order)


def clock_windows():
    targets = [return_board(d) for d in (3,4825,1846,1)]
    hits = [[] for _ in targets]
    d = 1
    for j in range(Q-1):
        m = return_board(d)
        for i, t in enumerate(targets):
            if t == m:
                hits[i].append(j)
        d = d*Z % Q
    check(d == 1 and pow(Z, (Q-1)//2, Q) == Q-1, "full clock period")
    starts = [0,27,440,625]
    phases = [42202,64127,32846,6371]
    for t, d, label in zip(starts, phases, (1,2,3,0)):
        check(42202*pow(Z,t,Q)%Q == d and return_board(d) == targets[label], "window")
    best = min(max(min((u-t)%(Q-1) for u in times) for times in hits)
               for times in hits for t in times)
    check(best == 625, "shortest four-board span")
    from returns_check import odd_step
    x = positive_start(17,11*(625+5),Q,42202)
    observed = []
    for j in range(631):
        observed.append(x % Q)
        if j < 630:
            for _ in range(7):
                x = odd_step(x)
    from returns_check import board
    for t, label in zip(starts,(1,2,3,0)):
        check(board(observed[t:t+6],Q) == as_rows(targets[label]), "literal long trajectory")
    print("four labeled windows on one finite trajectory, return starts", starts,
          "minimum span", best, "multiplicities", list(map(len,hits)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", action="store_true")
    parser.add_argument("--windows", action="store_true")
    parser.add_argument("--emit", action="store_true", help="output just eight full host adjacency lists")
    parser.add_argument("--four-matrices", action="store_true",
                        help="output five consecutive boards of the incident-distance witness")
    args = parser.parse_args()
    if args.four_matrices:
        incident_witness(emit=True)
        sys.exit(0)
    physical_cases(args.emit)
    if args.certificate:
        read_certificate()
    if args.windows:
        clock_windows()
