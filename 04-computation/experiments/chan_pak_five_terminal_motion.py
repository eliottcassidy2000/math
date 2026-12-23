"""Exact fixed-gap terminal motion. No external packages."""
from itertools import combinations
from math import gcd, isqrt
from chan_pak_prescribed_answer import read_code, strong
from chan_pak_independent_movers import slots
from chan_pak_splice_direct_dp import board, paths
from chan_pak_two_apex_23_61 import transfer

SEEDS = [
    ((1969,32996,282339), "110100111101111110110111011110101111",
                         "110011111110110111001111101101111111"),
    ((1993,33068,282267), "101011101111001110101111111111110111",
                         "110110011101110110101111111011111101"),
    ((2601,41076,336219), "101010011111010110101111101111111101",
                         "111001101111001111101111011011111100"),
    ((2627,41140,336105), "110110011110001111110111101111111101",
                         "111101001101101111010111011011111111"),
    ((637,14696,154599), "101101101111011111111110111111111011",
                         "101111011111101111111110111110111110"),
]


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-c[(i+1)%3]*b[(i+2)%3]) for i in range(3))


def motion(x):
    t, R = x, 0
    while t:
        t, bit = divmod(t, 2)
        R += bit * (t + (t & 1))
    c = (-1-R-3*x-(x&1), 3-R+3*x, 2*x)
    return R, c


def main():
    boards = []
    for (h,k,z),lo,hi in SEEDS:
        pair = [read_code(9, w) for w in (lo,hi)]
        for j, t in enumerate(pair):
            assert strong(t) and slots(t) == (h,k,z+240*j)
        boards.append(pair)
    lower = [s[0] for s in SEEDS]
    diffs = [tuple(b-a for a,b in zip(lower[0],w)) for w in lower[1:]]
    minors = [det(*triple) for triple in combinations(diffs,3)]
    assert gcd(*minors) == 5760
    print("ten strong boards, minors", minors)
    # Reversed edge with both apices winning on the final site,
    # implemented by swapping names of the two apices.
    for x in range(1,1025):
        R, c = motion(x)
        w = [int(d) for d in bin(x)[2:]] + [3]
        assert transfer(w)[1:] == c
        A = 97019 + 657759*x - 34965*R - 1969*(x&1)
        shift = 192 - 96*R - 24*(x&1)
        assert dot(c,lower[0]) == A and dot(c,lower[1]) == A + shift
        if x <= 2:
            for i in range(2):
                for j in range(2):
                    graph = board(w, boards[i][j])
                    assert strong(graph) and paths(graph) == A + i*shift + j*480*x
        g = gcd(*(dot(c,r) for r in diffs))
        v5 = 2 if ((x&1) and x%25 == 5 and R%25 == 8) else int(
            (x-(x&1)+1)%5 == 0 and (R-2-(x&1))%5 == 0)
        assert g == 2*5**v5
        if x in (1,24,555):
            print("address, carry, gcd", x, R, g)
        if x == 347:
            vals = [A+i*shift+j*480*x for i in range(2) for j in range(2)]
            for p in vals+[347]:
                assert p>1 and all(p%d for d in range(2,isqrt(p)+1))
                assert gcd(p, 15*34965*35061) == 1
            print("prime corners", vals)
    # Forward edge, final first-apex bit zero.
    c = (-1,4,2)
    assert transfer([2,1])[1:] == c
    for i in range(2):
        for j in range(2):
            graph = board([2,1], boards[2+i][j])
            assert strong(graph)
            assert paths(graph) == dot(c,lower[2+i])+480*j == 834141+2*i+480*j
    print("two parallel +2 shifts OK")


if __name__ == "__main__":
    main()
