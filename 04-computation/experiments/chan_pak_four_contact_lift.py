"""Exact four-contact tests from ordinary subset recursion. No external packages."""
from functools import lru_cache
from itertools import product, combinations
from fractions import Fraction as F


@lru_cache(None)
def counts(n, x, y):
    """Compute K_s for both contact masks, apex a beats b."""
    rows = [((1 << n)-(2 << i)) | ((~x >> i & 1) << n)
            | ((~y >> i & 1) << (n+1)) for i in range(n)]
    rows += [x | (2 << n), y]

    @lru_cache(None)
    def path(mask, last):
        if not mask:
            return 1
        subset = mask & rows[last] if last >= 0 else mask
        return sum(path(mask ^ (1 << i), i) for i in range(n+2) if subset >> i & 1)

    @lru_cache(None)
    def covers(mask, slots):
        if slots == 1:
            return path(mask, -1)
        sub, result = mask, 0
        while True:
            result += path(sub, -1)*covers(mask ^ sub, slots-1)
            if not sub:
                return result
            sub = (sub-1) & mask

    return tuple(covers((4 << n)-1, s) for s in (1,2,3))


def coefficient(n, i, j, k, l):
    out = [0]*3
    for a,b,c,d in product(range(2), repeat=4):
        x, y = (a << i)+(b << j), (c << k)+(d << l)
        for t, h in enumerate(counts(n,x,y)):
            out[t] += (-1)**(a+b+c+d)*h
    return out


def kernel(n, i, j, k, l, s):
    ans = 0
    for sig in (1,-1):
        r = s+sig if i < k < l < j else s
        if r:
            y = (r+1)**(l-k-1)+(r-1)**(l-k-1)
            ans += s**(n-j+i)*(s+sig)**(j-i-1)*F(y,r**(l-k))
    return ans


def check_frequencies():
    z = [F(i+1,i) for i in range(1,5)]
    ratios = z+[1/t for t in z]
    for u,v in combinations(ratios,2):
        d = abs(u.numerator*v.denominator-v.numerator*u.denominator)
        assert d
        for p in (2,3,5,7):
            while d % p == 0:
                d //= p
        assert d == 1
    for p in (7,11,23,61):
        def mod(t):
            return t.numerator*pow(t.denominator,-1,p) % p

        def signals(v):
            return [(sum(v[r-1]*(pow(mod(z[r-1]),d,p)*pow(r+1,-1,p)
                         + (pow(mod(z[r-2]),-d,p)*pow(r-1,-1,p) if r > 1 else 0))
                         for r in range(1,5))) % p for d in range(p-1)]

        for j in range(3):
            t = signals([int(i==j+1)-int(i==j) for i in range(4)])
            assert any(t[i] != t[-i] for i in range(1,p-1))
        if p == 7:
            for v in product(range(7), repeat=4):
                t = signals(v)
                invisible = all(t[i] == t[-i] for i in range(1,p-1))
                assert invisible == ((4*v[0]-v[1])%7 == (5*v[1]-4*v[2]-3*v[3])%7 == 0)


if __name__ == "__main__":
    check_frequencies()
    total = 0
    for n in range(4,8):
        for i,j in combinations(range(n),2):
            for k,l in combinations(range(n),2):
                if j < k or l < i or i < k < l < j:
                    direct = coefficient(n,i,j,k,l)
                    assert direct == [kernel(n,i,j,k,l,s) for s in (1,2,3)]
                    total += 1
    print(total, "quartic coefficients in three slots and all 2401 local vectors at 7")
