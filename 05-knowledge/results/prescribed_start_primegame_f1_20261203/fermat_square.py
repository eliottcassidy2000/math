"""The five-mark Fermat square and the 120 one-arc responses at each endpoint."""
from array import array
from itertools import combinations
from math import comb


def path_ends(outgoing):
    """counts[v][S] counts spanning paths of the induced set S ending at v."""
    n = len(outgoing)
    full = (1 << n) - 1
    incoming = [full ^ (row | (1 << v)) for v, row in enumerate(outgoing)]
    counts = [array('q', [0]) * (1 << n) for _ in outgoing]
    for v in range(n):
        counts[v][1 << v] = 1
    for mask in range(1, full + 1):
        ends = mask
        while ends:
            bit = ends & -ends
            ends ^= bit
            v = bit.bit_length() - 1
            rest = mask ^ bit
            if not rest:
                continue
            ways = 0
            previous = incoming[v] & rest
            while previous:
                predecessor = previous & -previous
                previous ^= predecessor
                ways += counts[predecessor.bit_length()-1][rest]
            counts[v][mask] = ways
    return counts


def gradients(board):
    n = len(board)
    full = (1 << n) - 1
    ends = path_ends(board)
    starts = path_ends([full ^ (row | (1 << v)) for v, row in enumerate(board)])
    h = sum(table[full] for table in ends)
    delta = {}
    for u, v in combinations(range(n), 2):
        if not (board[u] >> v & 1):
            u, v = v, u
        ub, vb = 1 << u, 1 << v
        others = full ^ ub ^ vb
        subset = others
        change = 0
        while True:
            complement = others ^ subset
            change += (ends[v][subset | vb] * starts[u][complement | ub]
                       - ends[u][subset | ub] * starts[v][complement | vb])
            if not subset:
                break
            subset = (subset - 1) & others
        delta[u, v] = change
    return h, delta


def ferrers_suffix():
    # Labels are the initial indices in the terminal transitive chain.
    order = list(range(1, 103))  # Increasing index (from sink to source).
    marks = (1, 3, 8, 31, 55)
    def score(labels):
        return sum(comb(labels.index(v) + 2, 3) for v in marks)
    def check_pair(labels, start):
        assert score(labels) == start
        upper = labels.copy()
        upper[0], upper[1] = upper[1], upper[0]
        assert {upper[0], upper[1]} == {1, 2} and score(upper) == start + 1
    check_pair(order, 32768)
    for i, j in ((8, 53), (31, 102)):
        order[i-1], order[j-1] = order[j-1], order[i-1]
    check_pair(order, 229379)
    return 2*32768+1, 2*229379+1


if __name__ == '__main__':
    lower = [65314, 65304, 57123, 65301, 65317, 65482, 65311, 65375,
             8192, 8448, 2816, 8960, 3840, 54276, 7936, 24320]
    from f1_check import strong
    cycles = [(2, 5, 6, 3), (2, 11, 13), (8, 13, 15)]
    patterns = {}
    for mask in range(8):
        upper = lower.copy()
        for i, cycle in enumerate(cycles):
            if mask >> i & 1:
                for u, v in zip(cycle, cycle[1:] + cycle[:1]):
                    assert upper[u] >> v & 1
                    upper[u] ^= 1 << v
                    upper[v] ^= 1 << u
        assert strong(upper)
        if mask in (0, 1, 3, 7):
            patterns[mask] = {(a,b,c) for a,b,c in combinations(range(16),3)
                              if (upper[a] >> b & 1) == (upper[b] >> c & 1) == (upper[c] >> a & 1)}
    assert all(len(pattern) == 32 for pattern in patterns.values())
    assert [len(patterns[a] - patterns[b]) for a,b in ((0,1),(1,3),(3,7))] == [7,9,5]
    assert len(patterns[0] & patterns[7]) == 13
    # Mask 7, the last board in this loop, is the septuple endpoint.
    for board, target in zip((lower, upper), ferrers_suffix()):
        h, delta = gradients(board)
        assert h == target and len(delta) == 120
        closest = min(abs(value) for value in delta.values() if value)
        assert (len(set(delta.values())), sum(value == 0 for value in delta.values()), closest) == (
            (114, 6, 974) if h == 65537 else (118, 2, 6790))
        assert all(board[7] >> v & 1 for v in (0,1,3))
        assert all(board[u] >> v & 1 for u,v in ((0,1),(1,3),(3,0)))
        print(h, 'distinct gains', len(set(delta.values())), 'neutral',
              sum(value == 0 for value in delta.values()), 'least nonzero magnitude',
              closest, 'unit odd-count rungs', {k:v for k,v in delta.items() if abs(v)==2})
