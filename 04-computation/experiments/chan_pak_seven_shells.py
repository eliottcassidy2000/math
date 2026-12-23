"""Strong shell certificate at 203 and 217, and protected responses at 23 and 29."""
from collections import Counter, defaultdict
from itertools import permutations, product, chain
from functools import lru_cache, reduce
from math import gcd, isqrt, prod
from operator import xor
from chan_pak_seven_lift import costs

# One certificate per strong class. Rows are outgoing masks.
REPRESENTATIVES = """
2 12 73 161 15 23 59 119
2 40 11 81 135 29 55 111
2 40 19 69 43 141 55 95
2 68 97 23 71 27 169 63
2 72 35 37 15 147 61 95
2 96 11 19 135 29 61 111
4 33 66 23 135 29 59 111
8 5 25 98 43 135 55 95
8 5 41 50 135 83 31 111
8 5 41 82 39 139 55 95
8 5 49 38 75 147 47 95
8 5 161 70 15 27 55 123
8 9 19 196 43 79 151 55
8 33 19 38 75 149 47 95
8 33 19 70 43 77 151 63
8 33 35 22 71 153 47 95
8 33 67 38 15 85 155 63
8 65 11 50 39 71 157 63
8 65 67 38 15 23 185 63
10 36 33 22 39 201 31 95
16 9 131 69 14 31 55 123
16 13 25 49 98 71 143 63
16 65 11 35 14 87 157 63
32 5 17 135 75 30 47 119
32 17 11 35 77 86 143 63
32 17 11 35 141 86 31 111
2 8 11 49 39 199 159 287 127
2 8 11 145 71 31 175 311 127
2 8 11 385 15 95 159 311 119
2 8 67 69 47 79 403 63 191
2 16 3 39 269 151 63 95 239
4 5 48 7 43 395 63 95 223
4 9 10 81 71 31 295 127 191
4 17 66 7 77 31 299 127 191
6 12 72 65 15 31 307 127 191
8 5 9 146 135 31 63 359 127
16 17 11 19 100 79 271 127 191
32 5 9 19 39 270 63 127 223
2 8 3 21 39 271 191 319 607 255
2 16 3 7 45 271 191 319 607 255
2 16 3 23 645 31 63 111 255 495
2 16 11 19 581 31 47 127 255 495
2 32 3 7 15 285 191 319 607 255
2 32 3 23 39 653 63 95 255 479
2 64 11 67 15 31 565 127 255 447
8 5 9 18 39 79 543 127 255 447
8 5 9 18 39 527 63 127 255 479
8 5 9 18 519 31 63 127 255 495
2 12 73 49 39 135 59 95
2 24 19 133 201 31 47 103
2 40 131 37 15 85 31 123
2 96 19 39 75 85 141 63
2 128 27 51 99 135 47 93
4 65 98 23 39 75 153 63
4 129 34 23 39 75 31 125
6 12 40 81 39 75 151 63
6 36 96 7 15 153 59 95
8 5 49 38 139 83 31 111
8 33 19 22 99 77 143 63
8 33 19 70 43 141 55 95
8 129 11 194 15 31 55 117
16 13 25 81 162 15 55 111
16 21 25 35 104 135 47 95
16 21 41 67 76 27 167 63
18 160 11 35 14 21 63 125
32 9 11 81 71 30 167 63
32 9 11 145 39 78 31 119
32 9 35 133 15 90 31 119
64 17 11 19 37 143 62 95
64 33 67 23 71 29 170 63
2 4 9 259 47 143 63 95 247
2 4 9 259 143 95 287 111 183
2 4 33 23 135 91 287 111 191
2 4 161 23 135 27 63 363 127
2 4 289 23 39 75 31 127 251
2 8 3 101 47 199 151 287 127
2 8 11 49 135 87 159 303 127
2 8 19 133 43 143 63 343 127
2 24 11 49 37 263 63 127 223
2 32 19 23 323 29 47 127 239
2 32 35 23 263 89 31 127 239
2 64 35 23 39 75 285 127 191
4 5 72 19 39 79 283 127 191
4 5 96 23 71 27 299 127 191
4 9 18 69 75 31 295 127 191
4 33 10 67 15 29 311 127 191
6 12 24 33 11 87 287 127 191
8 5 9 50 39 391 63 95 223
32 5 17 7 11 94 287 127 191
2 4 33 23 71 27 559 127 255 447
2 8 3 69 47 143 55 607 255 383
2 32 35 23 39 585 31 127 255 479
2 64 3 71 47 79 661 63 255 447
"""


def canonical(t):
    degrees = [x.bit_count() for x in t]
    groups = defaultdict(list)
    for j, row in enumerate(t):
        neighbors = sorted(degrees[i] for i in range(len(t)) if row >> i & 1)
        groups[degrees[j], tuple(neighbors)].append(j)

    def code(pi):
        p = list(chain.from_iterable(pi))
        return tuple(sum((t[j] >> i & 1) << k for k, i in enumerate(p)) for j in p)

    return min(map(code, product(*(permutations(groups[k]) for k in sorted(groups)))))


def check_board(t):
    n = len(t)
    assert all(0 <= x < (1 << n) and not (x >> i & 1) for i,x in enumerate(t))
    for j in range(n):
        for i in range(j):
            assert ((t[i] >> j) ^ (t[j] >> i)) & 1
        seen = 1 << j
        for _ in t:
            for i,row in enumerate(t):
                if seen >> i & 1:
                    seen |= row
        assert seen == (1 << n)-1


def coefficients(t, mark, cap):
    """Count exterior orders interleaved with exactly r indistinguishable visits."""
    n = len(t)

    @lru_cache(None)
    def visit(mask, r, last):
        if not (mask or r):
            return 1
        allowed = t[last] if last != n else (1 << n)-1
        total = visit(mask,r-1,mark) if r and (allowed >> mark & 1) else 0
        live = mask & allowed
        while live:
            bit = live & -live
            total += visit(mask ^ bit,r,bit.bit_length()-1)
            live -= bit
        return total

    exterior = (1 << n)-1-(1 << mark)
    return tuple(visit(exterior, r, n) for r in range(1,cap+1))


def example():
    w = [1,4,7,9,11,21,28,30]
    assert reduce(xor,w) == 23 and min(b-a for a,b in zip(w,w[1:])) > 1
    h,b,c = costs(31)(w)
    r,s,m = 4*c+10*b-3*h,15*b-7*h,4*c+9*b-h
    assert m % 7 == 0 and s-15*(r-m) == 23*h
    for n,a,factors in [
        (h,2,[2,2,3,43,1637617]),
        (r,2,[2,2,3,11,239894489,532035997]),
        (s,2,[2,2,47,1697,3079,6097717]),
        (m//7,3,[2,2,2,2,148819403,1010758367])
    ]:
        assert prod(factors)==n-1 and pow(a,n-1,n)==1
        for p in set(factors):
            assert p>=2 and all(p%d for d in range(2,isqrt(p)+1))
            assert gcd(pow(a,(n-1)//p,n)-1,n)==1
    print("Certified H,R,7R,S,7S,M-,M-/7",h,r,7*r,s,7*s,m,m//7)


def main():
    example()
    reps = [tuple(map(int,line.split())) for line in REPRESENTATIVES.splitlines() if line]
    assert len(set(map(canonical, reps))) == len(reps) == 93
    census, nearby = Counter(), Counter()
    for t in reps:
        check_board(t)
        h = coefficients(t,0,1)[0]
        census[h,len(t)] += 1
        for j in range(len(t)):
            a,b,c = coefficients(t,j,3)
            assert a == h
            if b == 147:
                nearby[a,c] += 1
    assert census == {(203,8):26, (203,9):12, (203,10):10,
                      (217,8):22, (217,9):19, (217,10):4}
    assert nearby == {(217,0):4}
    print("Strong census",census,"two-run coefficient 147",nearby)
    for t,j,expected in [
        ((54,44,24,49,34,4),1,(29,22,4)),
        ((222,236,152,240,98,197,132,16),6,(203,154,28)),
        ((46,60,24,48,33,4),0,(23,15,0)),
        ((246,252,152,113,96,196,132,24),0,(161,105,0)),
    ]:
        check_board(t)
        assert coefficients(t,j,len(t)) == expected+(0,)*(len(t)-3)
        print("Shell",t,"root",j,"coefficients",expected)


if __name__ == "__main__":
    main()
