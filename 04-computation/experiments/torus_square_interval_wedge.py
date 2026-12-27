"""Exact checks for the square-interval wedge and fourth moments."""
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt, prod


def check(ok):
    if not ok:
        raise ArithmeticError("square interval test failed")


def sieve(limit):
    a = bytearray([1]) * (limit+1)
    a[0] = a[1] = 0
    for p in range(2, isqrt(limit)+1):
        if a[p]:
            a[p*p::p] = bytes(1+(limit-p*p)//p)
    return a


def compare(cofactors, length, depth):
    # Interpolate from the fourth moments alone and bound both error signs.
    b = [j for j in range(2, 6*depth+8) if gcd(j, 24)==1]
    moments = [sum((Fraction(v, j**(4*k)) for j, v in cofactors.items()), Fraction())
               for k in range(1, depth+2)]
    count = cofactors[1]
    check(624*count >= 625*moments[1]-moments[0])
    coeffs = [1]
    den = 1
    for h, j in enumerate(b[:depth+1]):
        val = sum(u*v for u,v in zip(coeffs, moments))/den
        check(0 <= (-1)**h*(val-count) <= Fraction(length, j**4*den))
        if j**4 * den > 2*length:
            check(round(val)==count)
        coeffs = [j**4*x-y for x,y in zip([0]+coeffs, coeffs+[0])]
        den *= j**4-1


def degree_angle():
    # Machin identity and alternating series brackets for the degree convention.
    def arc(x,n):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    lo = 16*arc(Fraction(1,5),16)-4*arc(Fraction(1,239),7)
    hi = 16*arc(Fraction(1,5),17)-4*arc(Fraction(1,239),6)
    def cosine(x,n):
        return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(n))
    left = Fraction('0.99984774153108')
    right = Fraction('0.99984774153110')
    check(cosine(hi*left/180,6)>left and cosine(lo*right/180,7)<right)
    check(1/(1-(hi/180)**2/12)<Fraction('1.000026'))
    print("Degree cosine fixed point bracket and 1.000026 via rational bounds")


def main():
    degree_angle()
    end = 512
    prime = sieve(end*(end+2))
    total = rows = nonempty = projects = composite_only = 0
    threshold = 6*(sum(Fraction(1,j**5) for j in range(2,101) if gcd(j,24)==1)
                   + Fraction(1,4*100**4))
    check(threshold < Fraction(234,100000))
    for n in range(2, end+1):
        C = n*(n+1)
        M = n*(n+2)
        small = [p for p in range(2,n+1) if prime[p]]
        found = []
        for sign in (-1,1):
            groups = {}
            for h in range(1,n,2):
                x = C + sign*h
                if gcd(x,24)==1:
                    groups.setdefault(x%24,[]).append(x)
                check((x%24==1)==(x%8==1 and (x-1)%6==0))
                check((x%24==23)==(x%8==7 and (x+1)%6==0))
            for group in groups.values():
                qlist = []
                counts = Counter()
                L = len(group)
                for x in group:
                    q = x
                    for p in small:
                        while q%p==0:
                            q //= p
                    if q>1:
                        check(q>n and prime[q])
                        qlist.append(q)
                        counts[x//q] += 1
                        if 2*q>M:
                            found.append(x)
                check(len(set(qlist))==len(qlist))
                check((n*n)**L < prod(group) <= factorial(L-1)*M**len(small)*prod(qlist))
                compare(counts, L, 3)
                total += 1
                rows += L
                nonempty += bool(qlist)
                projects += counts[1]
                composite_only += bool(qlist) and counts[1]==0
        check(sorted(found)==[x for x in range(n*n+1,M+1) if prime[x]])
    check(composite_only>0 and projects>0)
    print("Square cells n=2..512, all nonempty reduced half-classes mod 24:",total)
    print("Rows, positive ranks, positive ranks without primes, prime entries:",
          rows,nonempty,composite_only,projects)
    print("Fourth moment constant < 0.00234, exact sign tests through degree four")


if __name__=="__main__":
    main()
