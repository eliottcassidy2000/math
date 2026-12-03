"""Check the two physical horizontal changes on triples 113,313 and primes 2447,2647."""
from math import comb
from prime_switches import dual, hamilton_count, join, strong, toggle, rooted_profile


def extend(board, outmask):
    bit = 1 << len(board)
    return [r if outmask >> i & 1 else r | bit for i,r in enumerate(board)] + [outmask]


def edit(board, pairs):
    for pair in pairs:
        board = toggle(board,pair)
    return board


def fixed_apex():
    base = [502,508,280,497,480,452,388,4,128]
    moves = ((0,2),(0,3),(1,2),(4,5),(5,7))
    end = edit(base, moves)
    vertices = [base, end, extend(base,405), extend(end,405)]
    assert edit(vertices[2],moves) == vertices[3]
    assert all(map(strong,vertices))
    assert list(map(hamilton_count,vertices)) == [113,313,791,2191]
    two = ((3,5),(5,8))
    alternate = edit(base,two)
    assert hamilton_count(alternate) == 313
    assert hamilton_count(extend(alternate,165)) == 2191
    assert [hamilton_count(extend(base,m)) for m in (405,417)] == [791,791]
    print("Five common flips on a fixed-apex insertion: 113,313,791,2191")


def upper_1400():
    left = (110,92,120,112,33,66,16)
    right = (94,108,120,112,98,1,32)
    before = toggle(join(left,dual(right)),(6,8))
    after = toggle(before,(13,8))
    assert (rooted_profile(left,6),rooted_profile(right,1),rooted_profile(toggle(right,(1,6)),1)) == (
        (71,75,29),(69,165,5),(111,147,13))
    assert strong(before) and strong(after)
    assert (hamilton_count(before),hamilton_count(after)) == (17129,18529)
    host = join(before, [(1<<j)-1 for j in range(35)])
    # A rank j in the suffix has physical site 13+j.
    moves = ((13,8),(28,27),(48,47))
    marks = tuple(13+j for j in (3,5,14,21,34))
    assert all(host[u] >> v & 1 for u,v in moves)
    labels = {13:9,8:16,28:8,27:17,48:18,47:7}
    unused = iter(sorted(set(range(1,50))-set(labels.values())))
    for i in range(49):
        if i not in labels:
            labels[i] = next(unused)
    assert len(set(labels.values())) == 49
    assert [labels[u]+labels[v] for u,v in moves] == [25,25,25]
    for board,h in ((host,17129),(edit(host,moves),18529)):
        assert 1+2*sum(comb(2+board[v].bit_count(),3) for v in marks) == h
    print("17129 -> 18529 on a strong 14-core; two suffix swaps supply 105+595")


if __name__ == '__main__':
    fixed_apex()
    upper_1400()
