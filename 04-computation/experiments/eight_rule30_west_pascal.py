"""Exact zero-west Rule 30, two-lag ranks, and doubling controls."""
from math import factorial, isqrt
from pathlib import Path
import sys
import hashlib


def require(test):
    if not test:
        raise ArithmeticError("failed certificate")


def valuation(n):
    return (n & -n).bit_length()-1


def kernel(n):
    return valuation(n*(n+1)) & 1 if n else 0


def packed(bits):
    return sum(b << i for i, b in enumerate(bits))


def mul(a,b,n):
    ans = 0
    while a:
        bit = a & -a
        ans ^= b << (bit.bit_length()-1)
        a -= bit
    return ans & ((1<<n)-1)


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            p = x.bit_length()
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)


def orbit(n, west=0):
    c, east, bonds = 0, 0, [0]*n
    high = max(n,west.bit_length())
    x = (1 << high) | sum((west>>i & 1) << (high-i-1)
                           for i in range(west.bit_length()))
    for t in range(n):
        c |= ((x>>high)&1) << t
        east |= ((x>>(high+1))&1) << t
        for r in range(1,n):
            bonds[r] |= int(((x>>(high-r))&3)==3) << t
        x = (x<<1) ^ (x | (x>>1))
    return c,east & (east>>1),bonds


def direct(n,west=0):
    c,m,w = orbit(n,west)
    ell = packed(kernel(t) for t in range(n+1))
    require(mul(ell,ell,n)<<1 & ((1<<n)-1) == (ell^(ell<<1)^2) & ((1<<n)-1))
    mask = (1<<n)-1
    h = 1 ^ (m<<1)
    p = 1
    defect = 0
    for r in range(1,n):
        p = mul(ell,p,n)
        if west>>(r-1)&1:
            defect ^= p
        h ^= mul(p,w[r],n)<<1
    h &= mask
    g = h ^ mul(ell,w[1],n-1)<<1
    require(h == (mul(3^(ell<<1),c,n)^defect))
    require(c == mul(ell>>1,h^defect,n))
    require(g == (((c^(c<<1)) & mask)^mul(ell<<1,c&(c>>1),n)^defect))
    return c,h,g


def lag_rows(x,a,b,d):
    L = a+b-1
    return [(x>>i ^ x>>(i+h)) & ((1<<d)-1)
            for h in [a,b] for i in range(L-h)]


def kernel_basis(rows,width):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    for j in range(width):
        if j not in pivots:
            w = 1<<j
            for i in sorted(pivots):
                w |= ((w & pivots[i]).bit_count() % 2)<<i
            yield w


def one_direction(rows,d):
    # Reversing every degree-(d-1) coefficient array preserves
    # whether its two-by-two polynomial determinant vanishes.
    basis = list(kernel_basis(rows,2*d))
    if not basis:
        return True
    q,mask = basis[0], (1<<d)-1
    return all(mul(q&mask,s>>d,2*d) == mul(q>>d,s&mask,2*d)
               for s in basis[1:])


def lagcheck(c,y,a,b,d):
    xrows, yrows = (lag_rows(x,a,b,d) for x in (c,y))
    rc, ry = rank(xrows), rank(yrows)
    rows = [x^(y<<d) for x,y in zip(xrows,yrows)]
    j = rank(rows)
    require(one_direction(rows,d))
    require(rank(xrows+yrows)==d and (rc==d or j==rc+d))
    return rc,ry,j


def large_clock(path,h0,g0):
    bits = Path(path).read_bytes()
    require(hashlib.sha256(bits).hexdigest() ==
            '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    size = (1<<22)+1
    c = int.from_bytes(bits[:size],"little")
    mask = int.from_bytes(bytes(kernel(i) for i in range(size)),"little")
    products = c & (c>>8)
    def value(k,p,x):
        d = 1<<k
        y = x ^ (x<<(8*p))
        a = c ^ (c<<(8*p))
        term = (y & mask & ((1<<(8*(d-1)))-1)).bit_count()
        term ^= k & y
        term ^= (a>>(8*d)) ^ (a>>(8*(d-1)))
        return term & 1
    for name,x,short in (('H',c,h0),('G',products,g0)):
        failures = []
        for k in range(2,22):
            p = factorial(isqrt(k))
            if value(k,p,x)==value(k+1,p,x):
                failures.append(k)
            if k<=7:
                D = 1<<k
                require(value(k,p,x)==(((short^(short<<p))>>D)&1))
        print(name,'zero outcomes at k =',failures)


def main():
    n = 512
    c,h,g = direct(n)
    if len(sys.argv)>1:
        large_clock(sys.argv[1],h,g)
    for west in range(1<<6):
        direct(16,west)
    print('true seed and 63 nonzero-west controls')
    a,b = 3,5
    while a+b+(a+b-1)//3 <= n:
        L = a+b-1
        d = L//3
        e = max(i for i in range(d+1) if 4*i*i+i<=L)
        print(a,b,d,lagcheck(c,h,a,b,d),e,lagcheck(c,g,a,b,e))
        a,b = b,a+b
    for w in (1,2,4,8,16,32,64,128,256):
        r,s = (rank((x>>i)&((1<<w)-1) for i in range(0,n,w)) for x in (c,h))
        require(s<=4*r and r<=4*s)
    tests = 0
    for d in range(1,5):
        L = 3*d
        for tail in range(1<<(L+d-2)):
            word = 1+(tail<<1)
            u = 3 ^ (packed(kernel(i) for i in range(L+d))<<1)
            lagcheck(word,mul(u,word,L+d),1,L,d)
            tests += 1
    print('arbitrary unit words',tests)
    for name,x in (('H',h),('G',g)):
        print(name,[(k, p, ((x^(x<<p))>>D ^ (x^(x<<p))>>(2*D)) & 1)
                    for k in range(2,8) for p in [factorial(isqrt(k))] for D in [1<<k]])
    word = int("1101100101"[::-1],2)
    response = mul(u,word,10)
    require(response == int("1001101011"[::-1],2))
    rows = [x^(y<<3) for x,y in zip(lag_rows(word,4,5,3),lag_rows(response,4,5,3))]
    require(not one_direction(rows,3))
    require(all((r&a).bit_count()%2 == 0 for r in rows for a in (35,12)))
    for p in range(1,6):
        for q in range(1 << p):
            c = 3 ^ (packed((q>>(i%p))&1 for i in range(n))<<2)
            B = c & (c>>1)
            ell = packed(kernel(i) for i in range(n))
            for x in (c,B):
                y = c ^ (c<<1) ^ mul(ell<<1,x,n)
                z = y ^ (y<<p)
                rhs = x^(x<<p)
                rhs ^= rhs<<1
                for D,E in ((16,32),(16,96),(64,128)):
                    require(((z>>(D-6))^(z>>(E-6)))&65535 == (rhs<<6)&65535)
    print('62 eventually periodic controls for both currents')


if __name__ == '__main__':
    main()
