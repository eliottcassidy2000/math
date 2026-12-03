"""Finite arithmetic checks for the five restricted positive tetrahedral rows."""
from itertools import combinations
from math import isqrt


def g(x):
    return 36*x**3 - x


def prime(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))


def local_checks():
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        for h in (1,2,3):
            q = p**h
            if p in (2,3):
                assert len({g(x) % q for x in range(q)}) == q
            else:
                critical = [x for x in range(q) if (108*x*x-1) % q == 0]
                assert len(critical) <= 2
                assert all((216*x) % p for x in critical)
        palette = {g(x) % p for x in range(p)}
        sums = {0}
        for _ in range(4):
            sums = {(r+s) % p for r in sums for s in palette}
        assert sums == set(range(p))
    # Count all lifts with prescribed fifth coordinate 0 modulo 5. The
    # expected p^4 multiplier per base solution is exact at every target.
    p, q = 5, 25
    def count(modulus, fifth):
        counts = [1] + [0]*(modulus-1)
        for domain in [range(modulus)]*4+[fifth]:
            residues = [g(x) % modulus for x in domain]
            counts = [sum(counts[(n-r) % modulus] for r in residues)
                      for n in range(modulus)]
        return counts
    base = count(p,[0])
    lifts = count(q,range(0,q,p))
    assert min(base) > 0
    assert all(lifts[r] == p**4*base[r%p] for r in range(q))
    for x in range(-6,8):
        for h in range(-5,8):
            for k in range(-7,6):
                assert g(x+h+k)-g(x+h)-g(x+k)+g(x) == 108*h*k*(2*x+h+k)


def lanes():
    witnesses = {}
    for xs in combinations(range(1,30),5):
        total = sum(map(g,xs))
        witnesses.setdefault(total,xs)
    p = next(n for n in sorted(witnesses) if prime(n) and 7*n in witnesses)
    for target in [p,7*p]:
        xs = witnesses[target]
        assert sum(map(g,xs)) == target
        print('Target',target,'centered indices',tuple(6*x for x in xs),
              'tetrahedral rows',tuple(map(g,xs)))


def ten_diagrams():
    p, z = 100_000_379, 21
    assert prime(p) and (12*z)**3 <= 100_000_000 <= (24*z)**3
    # Each row supplies the mark, the unmarked row polynomial, and four
    # parameters for each target. The tetrahedral convention is centered.
    octa = lambda x: (2*x**3+x)//3
    cube = lambda x: x**3
    ico = lambda x: 5*x*x*(x-1)//2+x
    dodeca = lambda x: 9*x*x*(x-1)//2+x
    cases = [
        (g(z), g, (29,43,108,112), (136,153,158,211)),
        (octa(6*z), lambda x: octa(3*x), (22,48,131,146), (30,63,263,273)),
        (cube(6*z), cube, (6,132,283,418), (74,350,413,836)),
        (ico(6*z), ico, (29,70,80,334), (13,318,463,528)),
        (dodeca(6*z), dodeca, (17,68,122,263), (1,171,331,483)),
    ]
    for mark, row, low, high in cases:
        assert mark + sum(map(row,low)) == p
        assert mark + sum(map(row,high)) == 7*p
    print('Ten diagrams verified at',p,'and',7*p,'with marked index',6*z)


if __name__ == '__main__':
    local_checks()
    lanes()
    ten_diagrams()
