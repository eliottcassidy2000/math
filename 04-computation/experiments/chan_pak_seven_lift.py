"""Ordered covers, the six-slot Fourier exception, and an exact Nim census."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import combinations, product
from math import prod
from operator import xor


def costs(n):
    kernel = [[s**(n-d)*((s+1)**(d-1)+(s-1)**(d-1)) for d in range(1,n)]
              for s in (1,2,3)]
    linear = [[sum(row[:n-j]) for j in range(n+1)] for row in kernel]

    def values(ones):  # labels are one-based
        ds = [j-i-1 for i,j in combinations(ones,2)]
        return tuple(s**(n+1)+sum(b[i] for i in ones)-sum(a[i] for i in ds)
                     for s,(a,b) in enumerate(zip(kernel,linear),1))
    return values


def direct(word):
    n = len(word)
    rows = [((1<<n)-(2<<i)) | ((1-word[i])<<n) for i in range(n)]
    rows.append(sum(bit<<i for i,bit in enumerate(word)))

    @lru_cache(None)
    def paths(mask, start):
        if not mask:
            return 1
        choices = rows[start] & mask if start >= 0 else mask
        return sum(paths(mask ^ (1<<i), i) for i in range(n+1) if choices >> i & 1)

    @lru_cache(None)
    def slots(mask, s):
        if s == 1:
            return paths(mask, -1)
        acc, sub = 0, mask
        while True:
            acc += paths(sub, -1)*slots(mask ^ sub, s-1)
            if not sub:
                return acc
            sub = (sub-1) & mask

    return tuple(slots((2<<n)-1, s) for s in (1,2,3))


def exception():
    zs = [F(2), F(1,2), F(3,2), F(2,3), F(4,3), F(3,4)]
    assert [prod(t.denominator*z-t.numerator for t in zs if t != z)
            for z in zs[::2]] == [120, F(-15,4), F(140,81)]
    # A=2,B=1,C=3. Frequencies 2,4,5,3,6 modulo seven.
    def k(d):
        return sum(a*pow(z,d,7) for z,a in zip((2,4,5,3,6),(1,1,5,5,6))) % 7
    assert k(0) == 4 and all(k(i)==k(-i) for i in range(6))
    # Diagonalize the circulant at all sixth roots of unity.
    assert [z for z in range(1,7) if not sum(k(i)*z**i for i in range(6)) % 7] == [1]
    for n in range(1,14):
        f = costs(n)
        for word in product(range(2), repeat=n):
            if n <= 8:
                assert direct(word) == f([i+1 for i,v in enumerate(word) if v])
            if any(a*b for a,b in zip(word,word[1:])):
                continue
            labels = [i+1 for i,v in enumerate(word) if v]
            h,b,c = f(labels)
            raw = 2*(h-1) + (b-2**(n+1))*pow(2,-n,7) + 3*(c-3**(n+1))*pow(3,-n,7)
            lin = sum(2*2**t + 5**t - 4**t + 3*(6**t-3**t) for t in (n-i for i in labels))
            val = lin-2*word[-1]+2*len(labels)-4*sum(k(i-j) for i in labels for j in labels)
            assert (val-raw)%7 == 0
            if n%2 and not word[-1]:
                u = sum((-1)**(i-1) for i in labels)
                assert (h-1-u-(u*u-len(labels))//2)%3 == (b-h)%3 == c%3 == 0
    for a,b,c,left,right in [(-3,10,4,1,2),(-7,15,0,4,0),(-1,9,4,2,4),(1,9,4,3,4)]:
        assert (3*a)%5 == left and (8*b+27*c*4)%5 == right


def census():
    f = costs(31)
    classes = Counter()
    lifted = locked = 0
    for t in combinations(range(1,25),8):
        w = [j+i for i,j in enumerate(t)]
        nim = reduce(xor, w)
        h,b,c = f(w)
        classes[nim,h%7,b%7,c%7] += 1
        if nim == 23:
            r = 4*c+10*b-3*h
            s = 15*b-7*h
            m = 4*c+9*b-h
            assert s-15*(r-m) == 23*h
            if (r-23)%49==0 and (s-23)%7==0 and m%7==0:
                lifted += 1
            if r % 7 and (m-7*r)%49 == (m+2*h-7*r)%49 == 0:
                assert h%49 == 0 and (s+90*r)%49 == 0
                locked += 1
    print("Words, classes, min, max, special fits", sum(classes.values()), len(classes),
          min(classes.values()), max(classes.values()), lifted)
    assert len(classes)==32*343 and min(classes.values())==8 and max(classes.values())==293
    assert lifted == 9 and locked == 14
    print("Shared first cofactor digit", locked)


if __name__ == "__main__":
    exception()
    census()
