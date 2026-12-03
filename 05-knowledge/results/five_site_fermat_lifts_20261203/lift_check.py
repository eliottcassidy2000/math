"""Finite certificates for the two synchronized Fermat rungs, without a search."""
from itertools import combinations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent /
                       "prescribed_start_primegame_f1_20261203"))
from f1_check import binary_rank, hamilton_count, strong


def dual(board):
    full = (1 << len(board)) - 1
    return [full ^ (1 << i) ^ row for i, row in enumerate(board)]


def flip(board, u, v):
    result = list(board)
    assert (result[u] >> v) & 1
    result[u] ^= 1 << v
    result[v] ^= 1 << u
    return result


def join(left, right):
    offset = len(left)
    all_right = ((1 << len(right)) - 1) << offset
    return [row | all_right for row in left] + [row << offset for row in right]


def rooted_profile(rows, root):
    n = len(rows)
    full = (1 << n) - 1
    start = [[0] * n for _ in range(full + 1)]
    end = [[0] * n for _ in range(full + 1)]
    counts = [0] * (full + 1)
    counts[0] = 1
    for mask in range(1, full + 1):
        for v in range(n):
            if not mask >> v & 1:
                continue
            rest = mask ^ (1 << v)
            start[mask][v] = (sum(start[rest][j] for j in range(n) if rows[v] >> j & 1)
                              if rest else 1)
            end[mask][v] = (sum(end[rest][j] for j in range(n) if rows[j] >> v & 1)
                            if rest else 1)
        counts[mask] = sum(start[mask])
    response = sum(start[m][root] * counts[full ^ m] for m in range(full+1))
    return counts[full], response, end[full][root]


# The right components below are stored in their dual orientation.
PARAMETERS = [
    ((4,5,24,19,131,31,63,111), 1, (32,5,65,23,39,78,155,63), 6),
    ((2,32,3,23,39,141,63,95), 6, (14,140,104,208,71,27,163,53), 1),
]
PROFILE_PAIRS = [
    ((79,133,19), (173,391,7), (161,398,6)),
    ((53,467,1), (657,908,98), (657,908,96)),
]
ARC_CHARTS = [
    ((9,8), (21,20), (26,25), (32,31)),
    ((8,12), (69,68), (77,76), (89,88)),
]
CUTS = [
    ((2,3,7,8,13,19,20,23,26,27,30,32), (8,14,15,21,22,25,27,31)),
    ((6,7,10,11,12,15,67,68,77,78,88,90), (14,69,77,78,87,88)),
]
MARKS = [(8, 21, 26, 31, 50), (60, 69, 76, 88, 8)]
HALF = [32768, 229379]


def core(i):
    left, a, right_dual, b = PARAMETERS[i]
    right = dual(right_dual)
    local = (0,1) if i == 0 else (0,4)
    new_right_dual = flip(right_dual, local[1], local[0])
    profiles = (rooted_profile(left,a), rooted_profile(right_dual,b),
                rooted_profile(new_right_dual,b))
    assert profiles == PROFILE_PAIRS[i]
    board = flip(join(left, right), a, 8+b)
    return dual(board) if i == 0 else board


def physical_host(i):
    board = core(i)
    if i == 0:
        # Prefix rank j has label j-1 (j = 17,...,51).
        return board + [(1 << v) - 1 for v in range(16,51)]
    # Suffix rank j has label 15+j (j = 1,...,75).
    return join(board, [(1 << v) - 1 for v in range(75)])


def entropy(rows, sites):
    complement = ((1 << len(rows)) - 1) ^ sum(1 << v for v in sites)
    return (binary_rank(rows[v] & complement for v in sites)
            + binary_rank((~rows[v]) & complement for v in sites))


def check(i):
    board = physical_host(i)
    arc = ARC_CHARTS[i][0]
    base_core = core(i)
    upper_core = flip(base_core, *arc)
    assert strong(base_core) and strong(upper_core)
    total = 2 * HALF[i] + 1
    assert (hamilton_count(base_core), hamilton_count(upper_core)) == (total, total+2)
    triangle_count = (26,36)[i]
    signatures = []
    for mask in range(16):
        bits = [(mask >> j) & 1 for j in range(4)]
        a, b, c, d = bits
        state = board
        for active, edge in zip(bits, ARC_CHARTS[i]):
            if active:
                state = flip(state, *edge)
        measured = tuple(entropy(state, query) for query in CUTS[i])
        predicted = (19+a+2*b+2*c-2*d, 14+2*b-2*c) if i == 0 else (
                     18+a+2*b+2*c-2*d, 8+2*c+2*d)
        assert measured == predicted
        assert comb(len(state),3) - sum(comb(row.bit_count(),2) for row in state) == triangle_count
        if mask in (0,15):
            rows = [1+state[v].bit_count() for v in MARKS[i]]
            assert min(rows)>=2
            score = sum(comb(x+1, 3) for x in rows)
            assert score == HALF[i]+int(mask==15)
        signatures.append(measured)
    assert len(set(signatures)) == 16
    # These same two small cuts on core labels single out the active arc
    # at both starts, among no flip and every reversal anywhere on the full host.
    queries = [tuple(v for v in range(16) if m >> v & 1) for m in (25856,38144)]
    def reading(state):
        return tuple(entropy(state, q) for q in queries)
    def check_all_neighbors(host):
        target = reading(flip(host,*arc))
        assert reading(host) != target
        choices = []
        for u, v in combinations(range(len(host)), 2):
            edge = (u,v) if host[u] >> v & 1 else (v,u)
            if reading(flip(host,*edge)) == target:
                choices.append(edge)
        assert choices == [arc]
        return target
    target = check_all_neighbors(board)
    for prefix_size in range(3):
        for suffix_size in range(3):
            extension = join(base_core, [(1 << v)-1 for v in range(suffix_size)])
            extension.extend((1 << v)-1 for v in range(16+suffix_size,
                                                        16+suffix_size+prefix_size))
            assert reading(extension) == reading(board)
            assert check_all_neighbors(extension) == target
    print(total, 'to', total+2, 'core arc', arc, 'triangles', triangle_count,
          'five-row scores', HALF[i], HALF[i]+1, 'entropy corners', len(set(signatures)),
          'arc selector', reading(board), target)



def check_prime_product():
    assert [pow(2,j,73) for j in range(9)] == [1,2,4,8,16,32,64,55,37]
    assert [pow(2,j,9) for j in range(6)] == [1,2,4,8,7,5]
    left = (510,1020,1016,1008,96,64,128,304,624,241)
    right_dual = (2,16,11,131,13,31,63,119)
    assert rooted_profile(left,9) == (167,731,1)
    assert rooted_profile(right_dual,1) == (73,73,17)
    assert rooted_profile(flip(right_dual,7,5),1) == (73,73,15)
    root_board = flip(join(left,dual(right_dual)),9,11)
    upper = flip(root_board,15,17)
    assert hamilton_count(root_board) == 65537 and hamilton_count(upper) == 65539
    board = join(root_board, [(1 << j)-1 for j in range(30)])
    board.extend((1 << j)-1 for j in (48,49,50))
    arcs = ((15,17),(28,27),(39,38),(44,43))
    marks = (27,39,44,17,50)
    cuts = ((15,16),(28,29,39,40),(28,29,37,39,44,45))
    readings = set()
    for mask in range(16):
        a,b,c,d = bits = [(mask >> j)&1 for j in range(4)]
        state = board
        for active, edge in zip(bits, arcs):
            if active:
                state = flip(state,*edge)
        assert comb(51,3) - sum(comb(row.bit_count(),2) for row in state) == 21
        signature = tuple(entropy(state,s) for s in cuts)
        assert signature == (2+2*a, 4+2*b+2*c, 8+2*b-2*c+2*d)
        readings.add(signature)
        if mask in (0,15):
            indices = [1+state[v].bit_count() for v in marks]
            assert min(indices) >= 2
            assert sum(comb(x+1,3) for x in indices) == 32768 + int(mask==15)
    assert len(readings) == 16
    print('Alternative 18-site pure endpoint-product core, 65537 to 65539, '
          '21 triangles, five positive rows, 3 cuts decode 16 corners.')


if __name__ == "__main__":
    check(0)
    check(1)
    check_prime_product()
