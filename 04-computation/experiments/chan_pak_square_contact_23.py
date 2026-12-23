"""Literal square contacts of the two paired shells anchored at 23."""
from itertools import combinations
from math import isqrt
from chan_pak_seven_shells import check_board, coefficients


def square(n):
    return isqrt(n)**2 == n


def cross(x, y):
    return square(x+7*y) and square(7*x+y)


def main():
    shell_data = [
        ((54,44,24,49,34,4),1,(29,22,4),1,29),
        ((222,236,152,240,98,197,132,16),6,(203,154,28),1,203),
        ((46,60,24,48,33,4),0,(23,15,0),2,53),
        ((246,252,152,113,96,196,132,24),0,(161,105,0),2,371),
    ]
    for board, mark, profile, n, height in shell_data:
        check_board(board)
        assert coefficients(board, mark, len(board)) == profile+(0,)*(len(board)-3)
        # A singleton gives one visit. A transitive pair also gives two
        # ordered covers by two nonempty paths.
        assert profile[0]+2*(n-1)*profile[1] == height
    pairs = [(i,j) for i,j in combinations(range(1,24),2)
             if cross(23+2*i,23+2*j)]
    assert pairs == [(3,15)]
    assert 29+7*53 == 20**2 and 7*29+53 == 16**2
    assert [isqrt(553+144*j) for j in (2,9,22)] == [29,43,61]
    assert [p for p in (23,29,43,61) if p%28 in (1,9,25)] == [29]
    print('Crossed pairs in shifted Q23 labels', pairs)
    for p, pattern in [(7,(1,1)), (23,(-1,1)), (61,(1,1))]:
        multipliers = ((1-7*90)%p, (7-90)%p)
        assert tuple(pow(a,(p-1)//2,p) for a in multipliers) == tuple(x%p for x in pattern)
        print(p, multipliers, pattern)
    # Small finite witnesses for the Pell construction. The proof covers
    # every prime, without a search limit on the second reading.
    for p in range(11,5000,2):
        if any(p%d == 0 for d in range(3,isqrt(p)+1,2)):
            continue
        if p%28 not in (1,9,25):
            continue
        r=next(i for i in range(p) if i*i%p==7)
        pairs={}
        for a in range(isqrt(3*p)+1):
            for b in range(isqrt(3*p//7)+1):
                v=(a-r*b)%p
                if v in pairs:
                    c,d=pairs[v]
                    u,w=a-c,b-d
                    if u*u-7*w*w==2*p:
                        u,w=(3*u-7*w)//2,(3*w-u)//2
                    assert u*u-7*w*w==p
                    break
                pairs[v]=(a,b)
            else:
                continue
            break
        A,B=4*u+14*w,2*u+4*w
        for _ in range(5):
            A,B=8*A+21*B,3*A+8*B
        y=4*B*B-7*p
        assert y>7*p and cross(p,y)


if __name__ == '__main__':
    main()
