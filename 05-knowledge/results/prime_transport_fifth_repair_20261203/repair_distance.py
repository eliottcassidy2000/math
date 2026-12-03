"""Exact Hamming distance to the relabelled two-flip endpoint, with mark 8 gaining one pentagon."""

from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import sys

PRIOR = Path(__file__).resolve().parent.parent / "growing_abc_prime_repair_20261203"
sys.path.insert(0, str(PRIOR))
from verify_repair import (OLD_MARKS, SHORT_CORE, changes, check, endpoint, factors, fixture,
                           reverse, rooted_pentagons, suffix_schedule)


def permuted(rows, p):
    return [sum((rows[u] >> v & 1) << j for j,v in enumerate(p)) for u in p]


def best_core_distance(old, goal):
    # p maps a physical site in old to an address of the target.
    initial = [0,13,2,3,4,5,6,7,1,9,10,11,12,8,14,15]
    best = len(changes(old, permuted(goal,initial)))
    source_bit = [0]*16
    target_bit = [0]*16
    for i in range(16):
        source_bit[i] = old[i] >> 8 & 1
        target_bit[i] = goal[i] >> 1 & 1

    def search(xs, ys, src, tgt, incurred):
        nonlocal best
        if incurred >= best:
            return
        if not xs:
            best = incurred
            return
        rem_x = sum(1<<i for i in xs)
        rem_y = sum(1<<j for j in ys)
        colmin = {j:999 for j in ys}
        rowmin = {}
        costs = {}
        for i in xs:
            da = (old[i]&rem_x).bit_count()
            for j in ys:
                cross = (src[i]^tgt[j]).bit_count()
                residual = abs(da-(goal[j]&rem_y).bit_count())
                costs[i,j] = 2*cross+residual, cross
                colmin[j] = min(colmin[j], 2*cross+residual)
            rowmin[i] = min(costs[i,j][0] for j in ys)
        lower = (max(sum(rowmin.values()),sum(colmin.values()))+1)//2
        if incurred+lower >= best:
            return
        i = max(xs,key=rowmin.get)
        nx = [v for v in xs if v!=i]
        ns = {v:2*src[v]+(old[v]>>i & 1) for v in nx}
        for j in sorted(ys,key=lambda j:costs[i,j]):
            ny = [v for v in ys if v!=j]
            nt = {v:2*tgt[v]+(goal[v]>>j & 1) for v in ny}
            search(nx, ny, ns, nt, incurred+costs[i,j][1])
    search([i for i in range(16) if i!=8], [i for i in range(16) if i!=1],source_bit,target_bit,0)
    return best,initial


def main():
    _, host, marks, edges, *_ = fixture(1)
    source = reverse(host,edges)
    old = factors(source)
    goal = reverse(old, SHORT_CORE)
    counts = rooted_pentagons(goal)
    check(rooted_pentagons(old)[8]==56 and [i for i,c in enumerate(counts) if c==57]==[1],
          'unique destination for mark 8')
    best,p = best_core_distance(old,goal)
    new = permuted(goal,p)
    core_flips = changes(old,new)
    check(best==len(core_flips)==12, 'minimal core distance')
    f = [comb(j+1,3) for j in range(86)]
    target = 229386-f[85]
    sums = defaultdict(list)
    for a,b in combinations(range(2,76),2):
        sums[f[a]+f[b]].append((a,b))
    rows = [(a,b,c,d) for z,pairs in sums.items() for a,b in pairs
            for c,d in sums.get(target-z,()) if b<c]
    old_ranks = (45,53,62,74)
    steps,ranks = min((sum(abs(i-j) for i,j in zip(old_ranks,t)),t) for t in rows)
    suffix = suffix_schedule(source,ranks)
    check(len(rows)==6 and steps==len(suffix)==14, 'minimal exterior distance')
    actual = endpoint(reverse(source,core_flips+suffix),OLD_MARKS,(*ranks,85),458773)
    check(actual==new and rooted_pentagons(actual)[8]==57,'physical marks')
    print("Core and suffix distances",best,steps,"total",len(core_flips+suffix))
    print("Core flips",core_flips)
    print("Suffix flips",suffix)


if __name__ == '__main__':
    main()
