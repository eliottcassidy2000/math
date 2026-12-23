"""Exact, small marked tournament certificates for arbitrary left extensions."""
from itertools import product
from math import isqrt

from chan_pak_1021_transport import direct
from chan_pak_last_win import P
from chan_pak_splice_direct_dp import board, paths

# Outneighbor masks. The two root rows relabel site 3 of 1021 and 1121 last.
ROOT = ([14,28,8,16,5], [14,12,8,16,7])
A = ([126,84,56,114,96,66,4], [126,84,56,114,32,66,20])
B = ([254,188,152,240,224,196,6,64], [254,188,152,240,160,196,22,64])
A7 = [510,436,376,498,224,448,386,260,16]
B7 = [510,428,120,368,226,448,386,268,20]
D = [74,124,121,112,97,1,32]
D7 = [394,508,505,496,353,449,385,16,128]


def check(rows):
    n = len(rows)
    for i, r in enumerate(rows):
        assert 0 <= r < 1 << n and not (r >> i & 1)
        assert all((r >> j & 1) != (rows[j] >> i & 1) for j in range(i))


def ending(rows):
    n = len(rows)
    q = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        q[1 << i][i] = 1
    for s in range(1, 1 << n):
        for i, v in enumerate(q[s]):
            if v:
                t = rows[i] & ~s
                while t:
                    bit = t & -t
                    q[s | bit][bit.bit_length()-1] += v
                    t -= bit
    return q


def data(rows, wins):
    check(rows)
    all_bits = (1 << len(rows))-1
    assert 0 <= wins <= all_bits
    e = ending(rows)
    starts = ending([all_bits ^ r ^ (1 << i) for i, r in enumerate(rows)])[-1]
    h = sum(starts)
    L = sum(v*(1 if s == all_bits else sum(e[s ^ all_bits]))
            for s in range(1, all_bits+1) for i, v in enumerate(e[s]) if not (wins >> i & 1))
    alpha = sum(v for i, v in enumerate(starts) if wins >> i & 1)
    return h, L, alpha, direct(rows, wins, 0, 0)


def join(rows, mask, left, tags):
    n = len(left)
    big = [v | (((1 << len(rows))-1) << n) for v in left] + [v << n for v in rows]
    wins = tags | (mask << n)
    return direct(big, wins, 0, 0)


def main():
    for k, rows in enumerate(ROOT):
        a = board((1,k,2,1), ())
        remove = lambda m: (m & 3) | ((m >> 3) << 2)
        assert rows == [remove(v) for i, v in enumerate(a) if i != 2]
        assert remove(a[2]) == 20
        assert data(rows,20) == (9,41,2,23+2*k)
    for pair, m, big, w, h, L, H in [
            (A,118,A7,502,29,91,49), (B,222,B7,478,77,371,215)]:
        assert sum(bin(i^j).count('1') for i,j in zip(*pair)) == 2
        for k, rows in enumerate(pair):
            assert data(rows,m) == (h,L,0,H+2*k)
        assert data(big,w) == (7*h,7*L,0,7*H)
        for rows, tags in ((pair[0],m), (pair[1],m), (big,w)):
            reach = ((1 << len(rows))-1) ^ tags
            for _ in rows:
                reach |= sum(1 << j for j, r in enumerate(rows) if r & reach)
            assert reach == (1 << len(rows))-1
        print(h,L,0,H, 'times seven',data(big,w))
    for j in (0,8):
        d = data(D,112+j)
        assert d == (31,184 if not j else 113,5 if not j else 10,61)
        assert data(D7,496+j) == tuple(7*v for v in d)
        print(d,'times seven',data(D7,496+j))
    for n in range(3):
        for word in product(range(4), repeat=n):
            left = [(1 << n)-(2 << i)+((1-(c >> 1)) << n) for i,c in enumerate(word)]
            left.append(sum((c >> 1) << i for i,c in enumerate(word)))
            tags = sum((c & 1) << i for i,c in enumerate(word))
            p = join(A[0],118,left,tags)
            assert join(A[1],118,left,tags) == p+2*paths(left)
            assert join(A7,502,left,tags) == p*7
    for x in (37,51,74,157):
        p = 49+120*x-29*P(x)
        print('twin',x,p,p+2,7*p)
        assert all(y % d for y in (p,p+2) for d in range(2,isqrt(y)+1))


if __name__ == "__main__":
    main()
