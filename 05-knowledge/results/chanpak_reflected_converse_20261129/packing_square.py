"""Read the five-site complement quotient and compare it with physical arc flips."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys

SOURCE = Path(__file__).resolve().parent.parent / 'merged_metagraph_black_quotient_bridges_20261020'
sys.path.insert(0, str(SOURCE))
from census import reflection, tournament
from triangle_ports import run_heights, midpoint


def packings(rows, all_lengths=False):
    """Index by the nondecreasing tuple of cycle lengths, keeping labeled cycle multiplicity."""
    n = len(rows)
    pack = Counter({(0, ()): 1})
    for k in range(3, n + 1, 1 if all_lengths else 2):
        for sites in combinations(range(n), k):
            support = sum(1 << v for v in sites)
            cycles = 0
            for tail in permutations(sites[1:]):
                word = (sites[0],) + tail
                cycles += all(rows[i] >> j & 1 for i, j in zip(word, word[1:]+word[:1]))
            if cycles:
                add = Counter({(m|support, ls+(k,)): count*cycles for (m,ls),count in pack.items()
                               if not m & support})
                pack.update(add)
    result = Counter()
    for (m,ls), count in pack.items():
        result[ls] += count
    return result


def square_census():
    atlas = json.loads((SOURCE / 'census_n5.json').read_text())
    channels = Counter()
    for t, node in enumerate(atlas['pi']):
        if node != 3:
            continue
        rows = tournament(t, 5, atlas['tiles'])
        for k, (x,y) in enumerate(atlas['tiles']):
            u = t ^ (1<<k)
            if atlas['pi'][u] != 6:
                continue
            i, j = 5-x, 5-y
            outside = 31 ^ (1<<i) ^ (1<<j)
            assert ((rows[i] & ~rows[j] & outside).bit_count() *
                    (rows[j] & ~rows[i] & outside).bit_count()) == 1
            refl = atlas['reflection_permutation']
            channels[reflection(t,refl)==t, reflection(u,refl)==u] += 1
    assert channels == Counter({(False,False):10,(True,False):2,(False,True):4})
    return channels


def core_with_blocks(blocks, a, b, flip):
    n = sum(map(len,blocks))
    rows = [0]*(n+2)
    off = 0
    for block in blocks:
        end = off+len(block)
        later = (1<<n)-(1<<end)
        for i,r in enumerate(block):
            rows[off+i] = later | (r<<off)
        off = end
    for vertex,mask in ((n,a),(n+1,b)):
        rows[vertex] = mask
        for j in range(n):
            if not(mask>>j&1):
                rows[j] |= 1<<vertex
    if flip:
        rows[n+1] |= 1<<n
    else:
        rows[n] |= 1<<(n+1)
    return rows


def change(blocks,a,b,all_lengths=False):
    delta = packings(core_with_blocks(blocks,a,b,True),all_lengths)
    delta.subtract(packings(core_with_blocks(blocks,a,b,False),all_lengths))
    return {k:v for k,v in delta.items() if v}


def check():
    print("11-to-13 rooted channels:", square_census())
    c3 = (2,4,1)
    assert change([c3],1,2) == {(5,):1}
    assert change([c3],1,2,True) == {(4,):-1,(5,):1}
    assert change([c3,c3],8,16,True) == {(4,):-1,(5,):1,(3,4):-1,(3,5):1}
    # A second triangle entirely in a flank produces exactly one new (3,5) packing.
    for common in range(8):
        assert change([c3,c3],common | 8,common | 16) == {(5,):1,(3,5):1}
    # Two nonzero balanced blocks can add or cancel on the same physical arc.
    assert change([c3,c3],1 | 8,2 | 16) == {(5,):2,(3,5):2}
    assert change([c3,c3],1 | 16,2 | 8) == {}
    for l,r in (((),()),((1,),(0,)),((1,0),(1,0,0)),((1,1,0),(0,1))):
        lo,hi=run_heights(l,r)
        assert midpoint(l,r)==lo+1==hi-1
    print("Balanced modules and transfer checks passed.")


if __name__ == '__main__':
    check()
