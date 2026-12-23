"""Two free apices and a primitive divisible pair of identical order."""
from functools import lru_cache
from itertools import product
from math import gcd, prod
from collections import Counter


def check(ok):
    if not ok:
        raise ArithmeticError("Two-apex certificate failed")


# Signed multiplicities in C minus B, and outgoing masks in each block.
BLOCKS = [
(-4, (0,)),
(-3, (6, 28, 24, 17, 1)),
(5, (46, 60, 56, 48, 1, 16)),
(1, (38, 60, 24, 49, 33, 4)),
(-1, (94, 12, 120, 48, 98, 67, 10)),
(1, (118, 124, 88, 113, 32, 68, 16)),
(-2, (190, 220, 120, 240, 224, 66, 129, 36)),
(-2, (126, 188, 216, 176, 224, 196, 10, 65)),
(-1, (142, 156, 248, 240, 97, 67, 131, 48)),
(2, (142, 92, 184, 240, 97, 195, 133, 18)),
(-5, (190, 220, 104, 240, 228, 194, 129, 4)),
(-1, (54, 188, 88, 241, 224, 196, 131, 5)),
(-1, (246, 44, 56, 209, 98, 200, 134, 22)),
(1, (126, 444, 376, 496, 480, 448, 130, 261, 65)),
(-1, (478, 444, 376, 240, 480, 321, 130, 292, 72)),
(-1, (414, 444, 504, 496, 480, 65, 387, 288, 32)),
(1, (414, 316, 504, 368, 480, 449, 131, 10, 192)),
(2, (286, 380, 312, 496, 480, 449, 133, 7, 192)),
(-1, (286, 380, 440, 112, 480, 193, 133, 267, 104)),
(1, (414, 508, 504, 432, 480, 449, 9, 320, 64)),
(1, (446, 476, 376, 496, 352, 450, 129, 276, 64)),
(-1, (254, 476, 312, 496, 352, 450, 132, 276, 65)),
(-2, (446, 444, 472, 368, 224, 452, 387, 264, 16)),
(1, (62, 380, 408, 112, 480, 196, 389, 267, 41)),
(-2, (494, 508, 248, 368, 417, 448, 400, 264, 4)),
(2, (462, 508, 440, 240, 289, 449, 404, 272, 8)),
(1, (366, 412, 504, 240, 481, 450, 386, 257, 8)),
(2, (366, 412, 248, 368, 481, 450, 130, 265, 68)),
(-1, (494, 476, 376, 432, 353, 450, 136, 276, 64)),
(-1, (302, 412, 248, 496, 353, 450, 131, 273, 68)),
(-1, (462, 284, 504, 240, 353, 451, 386, 18, 136)),
(-1, (414, 236, 504, 368, 98, 449, 385, 280, 18)),
(-1, (62, 492, 216, 496, 354, 452, 385, 273, 5)),
(-1, (382, 492, 344, 496, 418, 196, 400, 5, 160)),
(1, (382, 316, 232, 496, 484, 192, 386, 259, 36)),
(-1, (382, 444, 360, 496, 484, 192, 386, 261, 32)),
(1, (406, 508, 504, 369, 480, 65, 385, 296, 32)),
(1, (54, 348, 248, 305, 480, 194, 393, 267, 37)),
(1, (502, 508, 472, 497, 352, 452, 384, 16, 128)),
(1, (502, 508, 312, 209, 352, 456, 132, 276, 72)),
(1, (358, 508, 440, 497, 481, 448, 132, 257, 64)),
(1, (358, 508, 472, 497, 417, 68, 400, 33, 160)),
(-1, (374, 460, 504, 177, 482, 450, 392, 257, 8)),
(1, (310, 428, 504, 337, 226, 200, 387, 265, 48)),
(3, (438, 364, 120, 81, 418, 456, 145, 270, 76)),
(1, (90, 316, 313, 496, 224, 193, 390, 263, 49)),
(-1, (106, 188, 505, 496, 353, 448, 386, 273, 3))
]


@lru_cache(None)
def slots(rows):
    """Counts K_1, K_2, K_3 by direct ordered path covers, including empty paths."""
    n = len(rows)
    full = (1 << n) - 1
    for i, row in enumerate(rows):
        check(0 <= row <= full and not row >> i & 1)
        for j in range(i):
            check(((row >> j) ^ (rows[j] >> i)) & 1)
    ends = [[0]*n for _ in range(1 << n)]
    h = [1] * (1 << n)
    for mask in range(1, 1 << n):
        for i in range(n):
            if mask >> i & 1:
                prev = mask ^ (1 << i)
                ends[mask][i] = (sum(ends[prev][j] for j in range(n) if rows[j] >> i & 1)
                                 if prev else 1)
        h[mask] = sum(ends[mask])
    k2 = k3 = 0
    for m in range(1 << n):
        k2 += h[m]*h[m ^ full]
        s = m
        while True:
            k3 += h[m ^ full]*h[s]*h[s ^ m]
            if not s:
                break
            s = (s - 1) & m
    return h[-1], k2, k3


def covers(side=-1):
    """side=-1 is B and side=1 is C. The ordinal join multiplies the coordinates."""
    return tuple(prod(slots(rows)[i]**abs(k) for k,rows in BLOCKS if k*side > 0)
                 for i in range(3))


def response(word):
    """Weights on K_1, K_2, K_3. Letters 2*u+v, where u,v are wins by a,b."""
    total = [0,0,0]
    for order,letters in enumerate((word, tuple((x>>1)+2*(x&1) for x in word))):
        # Use the order index explicitly since the two sets of letters may agree.
        e = 1-order
        for assignment in product(range(3), repeat=len(word)):
            p,q,r = ([letters[i] for i,z in enumerate(assignment) if z==j] for j in range(3))
            x = p[-1]>>1 if p else 0
            i = q[0]>>1 if q else 0
            y = q[-1]&1 if q else 0
            j = r[0]&1 if r else 0
            gap = int(not q)
            tail = int(not r)
            total[0] += x*y*i*j-(x+y)*i*tail-e*x*gap*j+e*gap*tail
            total[1] += -(x+y)*i*j+e*gap*j+i*tail
            total[2] += i*j
    return tuple(total)


def fact(x):
    f = Counter()
    for p in range(2, 200):
        while x%p == 0:
            f[p] += 1
            x //= p
    check(x == 1)
    return dict(f)


def value(word, cov):
    return sum(a*b for a,b in zip(response(word),cov))


def main():
    lo = covers()
    hi = covers(1)
    check(gcd(*lo)==1 and hi == tuple(7*h for h in lo))
    check(gcd(lo[0],2*3*5*7*23*61)==1)
    for side in (-1,1):
        check(sum(abs(k)*len(t) for k,t in BLOCKS if k*side > 0)==275)
    print("Triple:",lo)
    for i,x in enumerate(lo,1):
        print(i,fact(x))
    check(response(()) == (1,0,0))
    check(response((2,)) == (1,1,0))
    check(response((2,1)) == (-1,4,2))
    check(response((1,)) == (1,2,0) and value((1,), (1,2,3)) == 5)
    check(response((3,0,2)) == (-7,12,4))
    check(gcd(value((3,0,2),lo), prod(lo)) == 7)
    w = (3,3)
    check(response(w) == (-11,5,4))
    check(gcd(value(w,lo), prod(lo)) == 1)
    check(value(w,hi) == 7*value(w,lo))
    print("Universal unit probe",w,response(w),value(w,lo))


if __name__ == '__main__':
    main()
