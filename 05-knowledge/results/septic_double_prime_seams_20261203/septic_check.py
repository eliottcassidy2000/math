"""Exact Dickson root, index and affine checks. Standard Python, no network."""
from itertools import product
from math import gcd, isqrt, lcm


def dickson(n, x, modulus):
    a, b = 2 % modulus, x % modulus
    for _ in range(n):
        a, b = b, (x*b-a) % modulus
    return a


def sieve(n):
    prime = bytearray([1])*(n+1)
    prime[:2] = bytes(2)
    for d in range(2, isqrt(n)+1):
        if prime[d]:
            prime[d*d::d] = bytes((n-d*d)//d+1)
    return [p for p, yes in enumerate(prime) if yes]


def roots(n, goal):
    return {x for x in range(n) if ((x**6-7*x**4+14*x*x-7)*x-goal) % n == 0}


def fibonacci(n, modulus):
    a, b = 0, 1
    for digit in bin(n)[2:]:
        even, odd = a*(2*b-a) % modulus, (a*a+b*b) % modulus
        a, b = (odd, (even+odd) % modulus) if digit == '1' else (even, odd)
    return a


def root_prediction(p, m):
    sign = 1 if p % 5 in (1, 4) else -1
    slope = p*sign % m
    if m in (5,7) and slope != 1:
        return 1
    if slope == 1:
        return m if fibonacci((p-sign)//m, p) == 0 else 0
    return None


def phi(n):
    return sum(gcd(j,n)==1 for j in range(1,n+1))


def affine_data():
    def fixed(s,b,k):
        v = list(range(7))
        for _ in range(k):
            v = [(s*x+b)%7 for x in v]
        return sum(i==x for i,x in enumerate(v))

    signatures = set()
    for s,b in product(range(1,7),range(7)):
        signatures.add(tuple(fixed(s,b,k) for k in (7,8,9)))
        scores = [fixed(s,b,k) for k in (5,7,9,13,21)]
        weight = sum(m*v for m,v in zip((3,1,2,1,1),scores))
        assert weight == 8*fixed(s,b,1) + 14*(s==1 and b!=0) + 18*(s in (2,4))
        for d in range(1,43):
            assert fixed(s,b,14*d) == fixed(s,b,7*d)+fixed(s,b,2*d)-fixed(s,b,d)
        assert fixed(s,b,2)-fixed(s,b,1) == 6*(s==6)
        assert fixed(s,b,7)-fixed(s,b,1) == 7*(s==1 and b!=0)
    assert signatures == {(7,7,7),(7,0,0),(1,7,1),(1,1,7),(1,1,1)}
    for m in range(3,41,2):
        residues = range(lcm(5,m))
        slopes = {n*(1 if n%5 in (1,4) else -1)%m
                  for n in residues if gcd(n,5*m)==1}
        assert slopes == {a for a in range(m) if gcd(a,m)==1}
        for n in range(1,36,2):
            h,g = lcm(m,n),gcd(m,n)
            assert (m*phi(m))*(n*phi(n)) == (h*phi(h))*(g*phi(g))
            assert len({(j%m,j%n) for j in range(h)}) == h


def dickson_coefficients(n):
    a, b = [2], [0,1]
    for _ in range(n):
        new = [0]+b
        for j,v in enumerate(a):
            new[j] -= v
        a,b = b,new
    return a


def multiplication_by_x(v, polynomial):
    return [a-v[-1]*b for a,b in zip([0]+v[:-1],polynomial[:-1])]


def basis_of_y(m, constant):
    polynomial = dickson_coefficients(m)
    polynomial[0] -= constant
    column = [1]+[0]*(m-1)
    columns = []
    for _ in range(m):
        columns.append(column)
        xx = multiplication_by_x(multiplication_by_x(column,polynomial),polynomial)
        column = [a-2*b for a,b in zip(xx,column)]
    return [list(row) for row in zip(*columns)]


def determinant(a):
    """Fraction-free elimination with exact pivot division."""
    a = [row[:] for row in a]
    previous, sign = 1, 1
    for k in range(len(a)-1):
        pivot = next(j for j in range(k,len(a)) if a[j][k])
        if pivot != k:
            a[pivot], a[k] = a[k], a[pivot]
            sign = -sign
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                numerator = a[i][j]*a[k][k]-a[i][k]*a[k][j]
                q,r = divmod(numerator,previous)
                assert r == 0
                a[i][j] = q
            a[i][k] = 0
        previous = a[k][k]
    return sign*a[-1][-1]


def order_checks():
    for m, c in product(range(1,32,2), (2,3,5,7,9)):
        basis = basis_of_y(m,c)
        assert all(v % c == 0 for row in basis[1::2] for v in row)
        assert abs(determinant(basis)) == c**(m//2)
    # Check the unique rational 3-adic residues at small precisions.
    for modulus in (3,9,27,81):
        assert len(roots(modulus,3)) == len(roots(modulus,7)) == 1
    for n in range(1,701):
        lo,hi = roots(n,3),roots(n,7)
        assert {(x*x-2)%n for x in lo} == hi and len(lo)==len(hi)
    for n in range(1,100):
        if gcd(n,14)==1:
            for multiplier in (2,4,7,14,28):
                for c in (3,7):
                    lifted = roots(multiplier*n, c)
                    assert {x%n for x in lifted} == roots(n,c) and len(lifted)==len(roots(n,c))
            assert not roots(49*n,3) and not roots(49*n,7)


def prime_checks():
    prime_list = sieve(100000)
    split_7, split_35 = [], []
    for p in prime_list:
        if p in (2,5,7):
            continue
        n7 = root_prediction(p,7)
        if p <= 3000:
            assert len(roots(p,3)) == len(roots(p,7)) == n7
        if n7 == 7:
            split_7.append(p)
        if p%35 == 1:
            both = n7==7 and root_prediction(p,5)==5
            assert both == (fibonacci((p-1)//35,p)==0)
            if both:
                split_35.append(p)
    assert split_7[:2] == [307,797] and split_35[:2] == [3571,4481]
    print("First five jointly split primes through 100000:", split_35[:5])
    print("First five split septic primes:",split_7[:5])
    for p in (233, 65537):
        r = roots(p,3)
        print("Prime, roots mod p, unique lifts mod 2p, 7p:",p,sorted(r),
              sorted(x+p*j for x in r for j in range(2) if (x+p*j)%2==1),
              sorted(x+p*j for x in r for j in range(7) if (x+p*j)%7==3))
    for h, expected in ((233,(1,1)), (1631,(1,0)), (65537,(1,1)), (458759,(1,1))):
        assert (len(roots(h,3)),len(roots(h+2,3))) == expected
    # Independently check the first joint split against both actual polynomials.
    p = split_35[0]
    assert sum(dickson(5,x,p)==3 for x in range(p)) == 5
    assert len(roots(p,3)) == 7
    assert sum(dickson(35,x,p)==3 for x in range(p)) == 35


if __name__ == "__main__":
    affine_data()
    order_checks()
    prime_checks()
    print("All affine, ring-index, CRT and root tests passed.")
