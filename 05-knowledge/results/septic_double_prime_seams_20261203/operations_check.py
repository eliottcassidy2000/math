"""Integer parent graphs, shifted gcds and certified septic behavior."""
from functools import reduce
from itertools import product
from math import gcd, isqrt


def traces(x, limit, modulus=None):
    out = [2, x]
    for _ in range(2, limit + 1):
        y = x * out[-1] - out[-2]
        out.append(y if modulus is None else y % modulus)
    return out


def valuation(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def factor(n):
    factors = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            factors[d] = 1 + factors.get(d, 0)
            n //= d
        d += 1
    if n > 1:
        factors[n] = 1
    return factors


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def check_parents(limit=2048):
    direct = [set() for _ in range(limit+1)]
    for a in range(2, isqrt(limit)+1):
        b, n = 2, a*a
        while n <= limit:
            direct[n].add((a,b))
            b, n = b+1, n*a
    for n in range(2, limit+1):
        f = factor(n)
        h = reduce(gcd, f.values())
        base = 1
        for p, e in f.items():
            base *= p ** (e//h)
        assert direct[n] == {(base**(h//b),b) for b in range(2,h+1) if h%b == 0}
        for a,b in direct[n]:
            assert (n%b == 0) == all(a%q == 0 for q in factor(b))
    assert direct[16] == {(2,4),(4,2)}


def check_gcd():
    for x in range(3,17):
        t = traces(x,72)
        for m,n in product(range(1,73),repeat=2):
            d = gcd(m,n)
            assert gcd(t[m]-2,t[n]-2) == t[d]-2
            term = t[d]+1
            if valuation(m,3) != valuation(n,3):
                term = gcd(3,term)
            assert gcd(t[m]+1,t[n]+1) == term


def E(x):
    return x**3+x*x-2*x-1


def pair_product(a,b,ell):
    # Reduce u²=3u−1 in the basis 1,u.
    i,j = a
    k,l = b
    return (i*k-j*l)%ell, (i*l+j*k+3*j*l)%ell


def power_u(n,ell):
    r, g = (1,0), (0,1)
    while n:
        if n & 1:
            r = pair_product(r,g,ell)
        n //= 2
        g = pair_product(g,g,ell)
    return r


def has_order(n,ell):
    return power_u(n,ell) == (1,0) and all(
        power_u(n//q,ell) != (1,0) for q in factor(n))


def fib_lucas(n):
    a,b = 0,1
    for _ in range(n):
        a,b = b,a+b
    return a, 2*b-a


def check_septics():
    residues = {1:(1,5),15:(3,23),29:(9,11),36:(13,25),43:(15,19),8:(17,27)}
    table = {(sgn*c)%56: val for val,cases in residues.items()
             for c in cases for sgn in (1,-1)}
    assert set(table) == {r for r in range(56) if gcd(r,56)==1}
    t = traces(3,57,49)
    assert t[56:] == [2,3]
    for r,v in table.items():
        assert E(t[r])*pow(29,-1,49)%49 == v
    companion = {(sign*r)%56: value for sign in (1,-1) for r,value in
                 [(1,1),(3,29),(5,8),(9,36),(11,1),(13,36),(15,29),(17,22),
                  (19,22),(23,43),(25,8),(27,43)]}
    for r,v in companion.items():
        assert E(-t[r])*pow(-13,-1,49)%49 == v
    assert {r for r in table if table[r] == companion[r] == 1} == {1,55}
    assert [(table[p%56],companion[p%56]) for p in (233,65537)] == [(29,36),(8,22)]
    for p, expected in [(233,1), (65537,-1)]:
        assert ((table[p%56]-1)//7 * pow(2*p,-1,7)) % 7 == expected % 7
    ell = 1991014061
    assert is_prime(ell) and ell == 4340*458759+1 and ell % 49 == 1
    assert has_order(458759, ell) and power_u((ell-1)//7,ell) == (1,0)
    for p in (11,13,17,19,23,29,31,61):
        fp,lp = fib_lucas(p)
        t = traces(3,7*p)
        qp, rem = divmod(E(t[p]),29)
        assert rem == 0 and qp%5 == 1
        rp,rem = divmod(-E(-t[p]),13)
        assert rem == 0 and rp%5 == 1 and E(t[2*p]) == 377*qp*rp
        assert fib_lucas(7*p) == (13*fp*rp, 29*lp*qp)
        if p == 13:
            assert valuation(rp,13) == 1
        assert t[2*p]-2 == 5*(lp*fp)**2 and t[7*p]-2 == (29*lp*qp)**2
        if p == 29:
            assert valuation(qp,29)==1 and (qp//29)%49 == 29
    for p,ell,source,expected in [(23,28657,"double",7),(23,1289,"septuple",0),
                                  (31,18229,"septuple",7),(61,1709,"septuple",0),
                                  (167,2339,"septuple",0)]:
        f,l = fib_lucas(p)
        q = fib_lucas(7*p)[1]//(29*l)
        assert is_prime(ell)
        order, source_value = (2*p,f) if source=="double" else (7*p,q)
        assert source_value % ell == 0 and has_order(order,ell)
        eps = 1 if ell%5 in (1,4) else -1
        assert (ell-eps)%7 == 0
        assert expected == (7 if power_u((ell-eps)//7,ell)==(1,0) else 0)
        if source=="septuple":
            assert (expected == 7) == ((ell-eps)%49 == 0)
        root_counts = []
        for target in (3,7):
            roots = sum((x**7-7*x**5+14*x**3-7*x-target)%ell==0 for x in range(ell))
            root_counts.append(roots)
        assert root_counts == [expected,expected]
        print(f"index {p}, {source} branch, prime {ell}, exact order {order}, roots {root_counts}")


if __name__ == "__main__":
    check_parents()
    check_gcd()
    check_septics()
    print("Checked all 24 invertible classes modulo 56 and both Fermat-switch residues.")
