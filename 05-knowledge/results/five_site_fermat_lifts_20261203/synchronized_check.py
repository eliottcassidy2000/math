"""Construct both positive five-row hosts and test all sixteen partial flips."""
from itertools import combinations
from math import comb, gcd


def theta(j):
    return comb(j + 1, 3)


def chain(n):
    # Site j (0-based) has index j+1 before its block is attached.
    return [(1 << j) - 1 for j in range(n)]


def join(left, right):
    cross = ((1 << len(right)) - 1) << len(left)
    return [out | cross for out in left] + [out << len(left) for out in right]


def flips(rows, edges):
    after = list(rows)
    for i, j in edges:
        assert after[i] >> j & 1
        after[i] ^= 1 << j
        after[j] ^= 1 << i
    return after


def path_count(rows):
    # Independent inclusion-exclusion. Count all walks of length n-1
    # visiting every vertex, which must visit each vertex exactly once.
    n = len(rows)
    total = 0
    for mask in range(1, 1 << n):
        sites = [v for v in range(n) if mask >> v & 1]
        neighbors = [[j for j in sites if rows[i] >> j & 1] for i in sites]
        ways = [1] * n
        for _ in range(n-1):
            ways = [sum(ways[j] for j in adj) for adj in neighbors]
            # Neighbors index the labelled board, so re-expand the compact vector.
            sparse = [0] * n
            for i, w in zip(sites, ways):
                sparse[i] = w
            ways = sparse
            if not any(ways):
                break
        total += (-1 if (n-len(sites)) % 2 else 1) * sum(ways)
    return total


def fixture(septuple):
    if septuple:
        core = [65282,65312,65283,65303,65319,65421,64831,65375,
                61440,28992,37632,9984,43008,50176,7168,18944]
        board = join(core, chain(75))
        marks = [15+45,15+54,15+61,15+73,8]
        edges = [(8,12), (69,68), (77,76), (89,88)]
        return core, board, marks, edges, [ -3160,-1431,1891,2701 ], 458759, 36
    old = [65284,48901,65304,65299,65411,65311,65343,65391,
           56832,63488,47616,57344,51200,37120,9218,16384]
    core = [65535 ^ row ^ (1 << i) for i, row in enumerate(old)]
    # Label the 16 core sites first, then each of the 35 upstream sites.
    board = core + [65535 | (row << 16) for row in chain(35)]
    marks = [8,21,26,31,50]
    edges = [(9,8), (21,20), (26,25), (32,31)]
    return core, board, marks, edges, [55,-231,-351,528], 65537, 26


def test(septuple, count_paths=False):
    core, board, marks, edges, unit_gains, h, c = fixture(septuple)
    source_degrees = sorted(row.bit_count() for row in board)
    for i, j in combinations(range(len(board)), 2):
        assert (board[i] >> j & 1) != (board[j] >> i & 1)
    assert len({v for edge in edges for v in edge}) == 8
    scores = []
    for mask in range(16):
        after = flips(board, [e for i,e in enumerate(edges) if mask >> i & 1])
        assert sorted(row.bit_count() for row in after) == source_degrees
        assert comb(len(board),3) - sum(comb(d,2) for d in source_degrees) == c
        indices = [after[i].bit_count() + 1 for i in marks]
        assert min(indices) >= 2
        score = sum(theta(i) for i in indices)
        scores.append(score)
        assert score == (h-1)//2 + sum(g for i,g in enumerate(unit_gains) if mask >> i & 1)
    assert scores.count((h+1)//2) == 1 and scores[-1] == (h+1)//2
    if count_paths:
        assert path_count(core) == h
        assert path_count(flips(core, [edges[0]])) == h + 2
    print('order', len(board), 'ordinary start', h, 'score corners', scores)


def layers(n):
    """Every sorted five-positive-index representation at height n."""
    stop = next(j for j in range(2, n+3) if theta(j) > n)
    from itertools import combinations_with_replacement
    from collections import defaultdict
    pairs = defaultdict(list)
    for i,j in combinations_with_replacement(range(2,stop), 2):
        pairs[theta(i)+theta(j)].append((i,j))
    for a,b,c in combinations_with_replacement(range(2,stop), 3):
        rem = n-theta(a)-theta(b)-theta(c)
        if rem >= 2*theta(c):
            for d,e in pairs.get(rem, ()):
                if c <= d:
                    yield a,b,c,d,e


def balanced_steps(n):
    # Count all pairs of positive diagrams that could be reached by four arcs
    # while preserving the two marked degree moments.
    old, new = list(layers(n)), list(layers(n+1))
    for a in old:
        for b in new:
            if sum(a) == sum(b) and sum(x*x for x in a) == sum(y*y for y in b):
                if sum(max(0, y-x) for x,y in zip(a,b)) <= 4:
                    return a,b
    return None


def pythagorean(a,b):
    m, n = a+b+1, abs(a-b)
    scale = gcd(m,n)**2
    return scale, ((m*m-n*n)//scale, (2*m*n)//scale, (m*m+n*n)//scale)


if __name__ == '__main__':
    import sys
    for septuple in (False, True):
        test(septuple, '--walks' in sys.argv)
    for n in (32768,229379):
        assert balanced_steps(n) is None
        indices = range(1, next(x for x in range(2,200) if theta(x) > n))
        assert not any(theta(x)+3*theta(x+2)+theta(w) == n for x in indices for w in indices)
    for a,b,c,d in ((10,32,21,26), (61,73,53,79)):
        scale, triple = pythagorean(a,b)
        other, prev = pythagorean(c,d)
        assert scale*triple[-1] - other*prev[-1] == 4
        print('Pythagorean triples with their square scales', scale, triple, other, prev)
