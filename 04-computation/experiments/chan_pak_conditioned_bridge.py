"""Local laws and composite-conductor checks for the conditioned bridge."""
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm

from chan_pak_independent_questions import apex, check, covers


def local():
    # Exact uniform local models, unrestricted and all three residue statuses.
    for ell in (3, 5, 7, 11):
        d = (ell-1)//2
        x = F(1, ell)
        for v, z in ((1, None), (1, 1), (1, 0), (0, 1), (0, 0)):
            rows = [(h,u) for h,u in product(range(ell), repeat=2)
                    if z is None or (h+2*v*u-z) % ell == 0]
            content = sum(x**(d-1) for h,u in rows if not h)/F(len(rows))
            bad = sum(1 if not u else x**(d-1) for h,u in rows if not h)/F(len(rows))
            if z is None:
                expected = x**d, x**d + x*x - x**(d+1)
            elif v:
                expected = x**d, x**d if z else x
            else:
                expected = (0,0) if z else (x**(d-1), x + x**(d-1) - x**d)
            check((content,bad) == expected, (ell,v,z,content,bad))
    print("20 conditional local laws")


def actual():
    # Attach the singleton right port (1,1) across the apex of the converse.
    count = 0
    for n in range(2, 8):
        for middle in product((0,1), repeat=n-2):
            w = (1,)+middle+(0,)
            a = apex(w)
            h = covers(a)[1]
            u = 1 + sum((1-x)<<i for i,x in enumerate(w))
            right = 1<<(n+2)
            sink = right//2
            rows = []
            for i in range(n+1):
                back = sum(((r>>i)&1)<<j for j,r in enumerate(a))
                rows.append(back + sink + (0 if i==n else right))
            rows.extend([right, 1<<n])
            check(covers(tuple(rows))[1] == h + 2*u, w)
            count += 1
    print("actual joins",count)


def mod(x, m):
    return x.numerator*pow(x.denominator,-1,m) % m


def kernels():
    # Test that reverse 1/2 contributes to the 2-jump together with H.
    ratios = [F(2), F(1,2), F(3,2), F(2,3), F(4,3), F(3,4)]
    for r in (F(2), F(3,2), F(4,3)):
        kernel = [1]
        for s in ratios:
            if s != r:
                kernel = [s.denominator*y-s.numerator*x
                          for x,y in zip(kernel+[0],[0]+kernel)]
        q = sum(c*r**i for i,c in enumerate(kernel))
        check(q != 0,r)
        for ell,a in product((17,19,23), (25, 35, 125, 289, 361, 391)):
            A = lcm(ell,a)
            def phase(i):
                d = abs(i)-1
                f = -F(2)**d/a
                if r != F(3,2):
                    f -= (F(4,3)**d+F(2,3)**d)/(9*ell)
                if r != F(4,3):
                    f -= (F(3,2)**d+F(1,2)**d)/(4*ell)
                return mod(A*f,A)
            def amplitude(start):
                v = sum(c*phase(start+i) for i,c in enumerate(kernel))
                return (v*mod(r**(-start), A)) % A
            jump = (amplitude(3)-amplitude(-11))%A
            expected = {F(2): F(-1,2*a)+F(1,2*ell),
                        F(3,2): F(-1,6*ell), F(4,3): F(-1,12*ell)}[r]
            check(jump == mod(A*q*expected,A), (a,ell,r))
            if r == 2:
                check((A//gcd(A,jump))*abs(q)*ell >= A, (a,ell))
    print("54 mixed shift-filter jumps")


if __name__ == "__main__":
    local()
    actual()
    kernels()
