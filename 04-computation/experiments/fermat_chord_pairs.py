"""Read the same pair as canonical columns, a circle point and adjacent marks."""
from itertools import combinations
from math import gcd, isqrt, prod

from fermat_adjacent_marks import DIVISORS, certify, word_at


def check(ok):
    if not ok:
        raise ArithmeticError("chord pair")


def valuation(x):
    check(x != 0)
    return (x & -x).bit_length()-1


def generator(M, d):
    # d is supplied from a complete known decomposition. Compute a generator
    # of the Gaussian ideal (d,1+iM), choosing the real coordinate odd.
    a, b, c, e = 1, M, d, 0
    while c or e:
        N = c*c+e*e
        u = (a*c+b*e+N//2)//N
        v = (b*c-a*e+N//2)//N
        a, b, c, e = c, e, a-u*c+v*e, b-u*e-v*c
    if not a % 2:
        a, b = b, -a
    check(a*a+b*b == d)
    return a, b


def check_width(n):
    m = 1 << (n-1)
    M = 1 << m
    P = M*M+1
    primes = DIVISORS.get(n, [])
    ps = primes+[P//prod(primes)]
    check(prod(ps) == P and len(ps) == len(set(ps)))
    for p in ps:
        certify(p)
    marks = word_at(1, [(p, 1) for p in ps], 2*m)
    actual = {z for z in marks if z+1 in marks}
    pairs, words, columns = set(), set(), {1}
    levels = []
    for count in range(1, len(ps)):
        for subset in combinations(ps, count):
            if ps[0] not in subset:
                continue
            d = prod(subset)
            g = P//d
            a, b = generator(M, d)
            c, e = (a+b*M)//d, (a*M-b)//d
            check(c*c+e*e == g and a*c-b*e == 1 and a*e+b*c == M)
            U, V = g*a*a, d*c*c
            X, Y = a*c+b*e, a*e-b*c
            check(U+V == P+X and U-V == M*Y)
            check(X*X+Y*Y == P and gcd(X, Y) == 1)
            check((U % 3 == 1)+(V % 3 == 1) == 1)
            w = U % M
            check(w == V % M and w not in words and w != 1)
            words.add(w)
            check(2*(w if w <= M//2 else w-M)-1 == X)
            low = (1+abs(X))//2
            digits = []
            for A in ((M+Y)//2, (M-Y)//2):
                D = M*A+low
                check(0 < A < M and 2 <= low < M)
                check(D == A*A+low*low)
                check(D*(D-abs(X)) % P == 0)
                check((D % 3 == 1) == ((A+low) % 3 == 1))
                digits.append(D)
            check(set(digits) == ({U,V} if X > 0 else {P-U,P-V}))
            j = valuation(b)
            check(valuation(low*(low-1)) == 2*j == 2*valuation((M+Y)//2))
            check(2 <= j == valuation(e) and 2*j < m and valuation(Y) == j+1)
            check(valuation(U-1) == valuation(V-1) == valuation(w-1) == 2*j)
            levels.append(2*j)
            for u in (U, V):
                check(u not in columns and 1 < u < P and u % 2)
                columns.add(u)
                h = isqrt(u*(P-u))
                check(h*h == u*(P-u) and (M*u % P in (h, P-h)))
            i = U*pow(X, -1, P) % P
            z = min((-i) % P, (i-1) % P)
            check(z not in pairs and z in actual)
            pairs.add(z)
            if n == 5:
                print("F5 U V X abs(Y) w z", U, V, X, abs(Y), w, z)
    check(actual == pairs)
    if levels:
        check(levels.count(min(levels)) == 1 << (len(ps)-2))
    if n <= 4:
        full = set()
        for u in range(1, P, 2):
            h = isqrt(u*(P-u))
            if h*h == u*(P-u) and M*u % P in (h, P-h):
                full.add(u)
        check(columns == full)
    print(n, len(columns), len(pairs), sorted(levels))


if __name__ == "__main__":
    for n in range(3, 10):
        check_width(n)
