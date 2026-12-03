"""Replay the actual 35-site square labels and the two independent Pollock increments."""
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, isqrt
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RESULTS / 'prime_transport_fifth_repair_20261203'))
from repair_family import core, delta_edges, hamilton_count, indices, ranked_suffix, rooted_profile, join
from lift_check import entropy


def row(j):
    return comb(j+1, 3)


def is_square(n):
    return isqrt(n)**2 == n


def cycles(board, mark):
    return {(mark,)+p for p in permutations([v for v in range(len(board)) if v!=mark], 4)
            if all(board[u] >> v & 1 for u,v in zip((mark,)+p, p+(mark,)))}


def square_thirty():
    ports = ((188,137,242,244,194,146,35,64), (148,137,242,245,130,147,51,64))
    rows = ((5,14,15,18,34), (6,14,15,18,34))
    cores = [core(5, port, 7) for port in ports]
    hosts = [ranked_suffix(b, 20, r[:-1]) for b,r in zip(cores, rows)]
    fixed = {0:21, 11:28, 13:8, 14:1, 6:15, 10:14, 7:22, 12:27, 23:29, 15:7}
    remaining = iter(sorted(set(range(1,36))-set(fixed.values())))
    labels = [fixed[i] if i in fixed else next(remaining) for i in range(35)]
    assert set(labels) == set(range(1,36))
    flips = {(labels[i],labels[j]) for i,j in delta_edges(*hosts)}
    assert flips == {(14,22), (27,22), (8,28), (29,7)}
    assert all(is_square(i+j) for i,j in flips)
    ordinary = []
    supported = []
    for b,host,rank,target in zip(cores, hosts, rows, (17099,17129)):
        assert hamilton_count(b) == target == 1+2*sum(row(j) for j in rank)
        assert indices(host,(15,16,17,18,0)) == rank
        # All remaining sites lie downstream, so a cycle through site 0 stays here.
        marked = {tuple(labels[i] for i in p) for p in cycles(b,0)}
        ordinary.append(marked)
        supported.append({p for p in marked if all(is_square(i+j)
                          for i,j in zip(p,p[1:]+p[:1]))})
    new = {(21,28,8,1,15)}
    assert tuple(map(len,ordinary)) == (28,29)
    assert ordinary[1]-ordinary[0] == new and not ordinary[0]-ordinary[1]
    assert supported == [set(),new]
    print('Square-labelled flips:', sorted(flips), 'new directed pentagon:', new)
    # Keep both published endpoints on exactly these labels, and insert an earlier stage.
    new_port = (330,508,505,432,97,193,392,273,48)
    assert rooted_profile(new_port,3) == (591,1315,67)
    start = join(core(3,new_port,3),[0])
    order = (0,1,2,3,13,8,4,14,5,7,6,10,9,12,11)
    aligned = [sum(((start[u] >> v) & 1) << j for j,v in enumerate(order)) for u in order]
    assert hamilton_count(aligned) == 17087
    assert (len(cycles(aligned,0)),len(cycles(aligned,0) & cycles(cores[0],0))) == (27,7)
    initial = (8,11,13,20,34)
    assert 1+2*sum(row(j) for j in initial) == 17087
    initial_host = ranked_suffix(aligned,20,initial[:-1])
    assert indices(initial_host,(15,16,17,18,0)) == initial
    assert len(delta_edges(initial_host,hosts[0])) == 19
    assert rooted_profile(ports[1],7)[2] == 64
    lower_ports = ((282,508,505,432,480,193,393,257,32),
                   (490,508,217,496,481,324,384,288,4))
    for port,ranks,height,endpoint in zip(lower_ports,((2,4,5,11,18),(3,4,5,11,18)),
                                          (2441,2447),(67,64)):
        board = core(1,port,7)
        assert hamilton_count(board) == height == 1+2*sum(row(j) for j in ranks)
        assert rooted_profile(port,7)[2] == endpoint
        host = ranked_suffix(board,18,ranks)
        assert indices(host,range(len(board),len(board)+5)) == ranks
    print('Original host with initial stage:', (17087,17099,17129), 'products', (67,94,64))



def triple_remainders(height, pair):
    remaining = (height-1)//2 - sum(row(j) for j in pair)
    bound = 2
    while row(bound) <= remaining:
        bound += 1
    return [r for r in combinations_with_replacement(range(2,bound),3)
            if sum(row(j) for j in r) == remaining]


def strict_rows():
    for p in (2447,2647,3761):
        for target in (p,7*p):
            assert not triple_remainders(target,(4,6))
    assert triple_remainders(17099,(3,5)) == [(21,26,29)]
    print('No final ranks 4 and 6 together at either endpoint of all three prime pairs.')


# Entries hold the rooted dual outmasks and the fixed suffix ranks at each stage.
CASES = {
    2647: (
        (
            ((258, 48, 259, 7, 333, 413, 303, 351, 10), (2, 4, 9, 11, 18)),
            ((274, 56, 275, 261, 328, 29, 303, 383, 34), (3, 4, 9, 11, 18)),
        ),
        (
            ((32, 273, 259, 103, 13, 150, 311, 351, 57), (7, 12, 17, 21, 34)),
            ((64, 257, 259, 39, 15, 151, 318, 351, 57), (8, 9, 18, 21, 34)),
            ((64, 257, 291, 55, 263, 211, 30, 351, 105), (8, 10, 19, 20, 34)),
        ),
    ),
    3761: (
        (
            ((132, 9, 82, 165, 43, 71, 155, 54), (2, 6, 7, 14, 20)),
            ((132, 105, 122, 161, 43, 65, 153, 54), (3, 6, 7, 14, 20)),
        ),
        (
            ((2, 36, 145, 7, 427, 205, 287, 331, 47), (3, 12, 19, 27, 37)),
            ((18, 36, 273, 7, 170, 77, 287, 367, 59), (3, 9, 18, 26, 38)),
            ((18, 4, 345, 3, 490, 79, 267, 111, 171), (4, 9, 18, 26, 38)),
        ),
    ),
    2447: (
        (
            ((2, 272, 3, 23, 357, 399, 303, 351, 13), (2, 4, 5, 11, 18)),
            ((34, 272, 3, 151, 293, 398, 447, 279, 13), (3, 4, 5, 11, 18)),
        ),
        (
            ((16, 265, 267, 17, 326, 95, 399, 63, 169), (3, 6, 11, 24, 33)),
            ((32, 9, 3, 21, 327, 94, 399, 319, 47), (4, 6, 11, 24, 33)),
            ((288, 13, 257, 149, 295, 14, 191, 311, 106), (3, 7, 11, 24, 33)),
        ),
    ),
}

# Endpoints are covered by two independent signs of the joined count formula:
# the ordinary count uses the unweighted tournament, while both products are e_A e_B.
PENTAGONS = {
    2447: ((10,12), (31,32,33)),
    2647: ((7,9), (29,30,31)),
    3761: ((17,19), (33,34,35)),
}
PRODUCTS = {
    2447: ((22,34), (22,37,34)),
    2647: ((89,83), (89,77,83)),
    3761: ((49,43), (49,82,43)),
}


def composed(p):
    step = 12 if p == 2447 else 30
    targets = ((p-6, p), (7*p-42, 7*p-42+step, 7*p))
    diagrams = []
    for lane, states in enumerate(CASES[p]):
        k = (1,3)[lane]
        cap = max(r for _, ranks in states for r in ranks)
        previous = None
        for j,(port,ranks) in enumerate(states):
            source = len(port)-1
            h,r,e = rooted_profile(port,source)
            assert (1+2**k)*(h+r)-e == targets[lane][j]
            assert e == PRODUCTS[p][lane][j]
            board = core(k,port,source)
            assert hamilton_count(board) == targets[lane][j]
            assert len(cycles(board,0)) == PENTAGONS[p][lane][j]
            host = ranked_suffix(board, cap, ranks)
            marks = range(len(board), len(board)+5)
            assert indices(host,marks) == ranks
            assert 2*sum(row(t) for t in ranks)+1 == targets[lane][j]
            if previous is not None:
                edits = delta_edges(previous, host)
                core_edits = sum(max(i,j)<len(board) for i,j in edits)
                assert all((u<len(board)) == (v<len(board)) for u,v in edits)
                assert len(edits)-core_edits == sum(abs(x-y) for x,y in zip(ranks,old_ranks))
                diagrams.append((previous,host,edits))
            previous, old_ranks = host, ranks
    assert PRODUCTS[p][0] == (PRODUCTS[p][1][0],PRODUCTS[p][1][-1])
    print(p, 'heights', targets, 'full-host flip counts', [len(es) for a,b,es in diagrams])
    return diagrams


# Each record is (queried sites, entropy at the terminal board, remaining states).
CUTS = {
    2447: (
        (
            ((1, 7, 8, 9, 10, 12, 16, 17), 13, 4),
            ((5, 8, 9, 12, 16, 17, 18, 25), 9, 1),
        ),
        (
            ((0, 4, 5, 6, 8, 9, 21, 22, 29), 17, 8),
            ((7, 8, 9, 10, 12, 21, 36), 14, 2),
            ((5, 6, 7, 8, 10, 21, 29), 10, 1),
        ),
        (
            ((5, 6, 7, 9, 10, 12, 15, 21, 23), 8, 32),
            ((5, 6, 8, 10, 11, 21, 22, 23), 8, 1),
        ),
    ),
    2647: (
        (
            ((0, 6, 7, 10, 11, 16, 18, 24), 13, 4),
            ((6, 7, 8, 10, 12, 16, 17, 19, 23), 15, 1),
        ),
        (
            ((8, 9, 10, 14, 15, 16, 34, 45), 10, 4),
            ((0, 5, 6, 9, 12, 15, 20, 26, 45), 14, 1),
        ),
        (
            ((7, 9, 10, 15, 16, 17), 8, 16),
            ((7, 9, 13, 14, 15, 16, 37), 14, 4),
            ((5, 7, 8, 10, 11, 17), 10, 2),
            ((5, 8, 11, 16, 17), 8, 1),
        ),
    ),
    3761: (
        (
            ((4, 6, 8, 11, 18, 21), 8, 4),
            ((4, 6, 9, 10, 17), 8, 1),
        ),
        (
            ((9, 12, 15, 18, 25), 6, 32),
            ((5, 7, 10, 12, 17, 34, 40), 10, 4),
            ((5, 26, 33, 34, 41), 10, 2),
            ((0, 7, 11, 12, 13, 26, 28, 41), 16, 1),
        ),
        (
            ((6, 8, 9, 14, 18, 21), 8, 8),
            ((6, 7, 8, 9, 12, 27, 38), 14, 2),
            ((8, 12, 14, 22, 24, 39), 10, 1),
        ),
    ),
}


def check_queries(before, after, edges, queries):
    # Compare against every subset of the actual different arcs on the full host.
    states = [tuple(before)]
    for i,j in edges:
        changed = []
        for old in states:
            new = list(old)
            new[i] ^= 1 << j
            new[j] ^= 1 << i
            changed.append(tuple(new))
        states.extend(changed)
    assert states[-1] == tuple(after) and len(set(states)) == 2**len(edges)
    for cut,target,left in queries:
        states = [s for s in states if entropy(s,cut) == target]
        assert len(states) == left
    assert states == [tuple(after)]


if __name__ == '__main__':
    square_thirty()
    strict_rows()
    for p in sorted(CASES):
        for diagram, queries in zip(composed(p), CUTS[p]):
            check_queries(*diagram,queries)
