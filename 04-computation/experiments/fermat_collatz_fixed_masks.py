"""Near-doubling and singular fixed-square controls. Standard library only."""
from fractions import Fraction as F
from math import gcd, prod


def check(b):
    if not b:
        raise ArithmeticError("near-doubling check failed")


def sieve_check():
    n = 33
    m = 1 << 27
    check((1 << (n-1)) > (n+2) * 128 * ((n+1)*(2*n+5)+1))
    check(4500002 * 29 < m)
    lower = [F(7, 4)+F(117, 20)*max(F(0), F(i, 32)-F(1, 29))
             for i in range(32)]
    check(max(lower) < 8)
    check(prod(lower) > F(403, 100)**32)
    check(F(403, 400)**128 > 2)
    check((7*m)//4 == 234881024)
    print('sieve block floor > 4.03, D', (7*m)//4)


def jac(a, p):
    v = 1
    a %= p
    while a:
        while a % 2 == 0:
            if p % 8 in (3, 5):
                v *= -1
            a //= 2
        if (a & p & 3) == 3:
            v *= -1
        a, p = p % a, a
    return v if p == 1 else 0


def half_counts(p):
    h = [0]*p
    for y in range(1, (p+1)//2):
        h[y*y % p] += 1
    fixed = [i for i in range(1, p) if (i*i-i) % p == 0]
    return [sum(h[s*i % p] for i in fixed) for s in range(p)]


def rank(word):
    # Multiply by successive powers (1+T)^d, d a descending dyadic length.
    s = len(word)
    x = int(''.join(str(b) for b in word), 2)
    check(s & (s-1) == 0 and x)
    mask = (1 << s)-1
    d, last = s//2, 0
    while d:
        y = x ^ (((x << d) & mask) | (x >> (s-d)))
        if y:
            x = y
            last += d
        d //= 2
    return last+1


def prime_control(n):
    k = 2**n
    p = 2**k+1
    g = 3 * pow(2, -1, p) % p
    counts = half_counts(p)
    x = 28
    a, b = [], []
    for i in range(p-1):
        y = (x-1) % p
        v = (pow(g, -i, p) - 28) % p
        a.append(counts[y] & 1)
        b.append(counts[27*y % p] & 1)
        check(counts[v] == counts[(27 if i%2 else 1)*y % p])
        x = x*g % p
    check([sum(b[j::k]) % 2 for j in range(k)] == [1, 0]*(k//2))
    ra, rb = rank(a), rank(b)
    check(ra == p-1 and rb == p-1-k+2)
    print('F', n, 'ranks', ra, rb)


def aux_control(factors):
    p = prod(q**e for q, e in factors)
    counts = half_counts(p)
    g = 3 * pow(2, -1, p) % p
    x, y = 28, 1
    hist = [0]*(len(factors)+1)
    for s in range(p):
        z = sum(s*s % q**e == 0 for q, e in factors)
        hist[z] += 1
        check((counts[s*s % p] - (1 << z)*((3**(len(factors)-z)-1)//2)) % 8 == 0)
        check(counts[(y-28) % p] == counts[(27 if s%2 else 1)*(x-1) % p])
        x = x*g % p
        y = y*pow(g, -1, p) % p
    print('aux', p, 'killed-coordinate histogram', hist)


if __name__ == '__main__':
    sieve_check()
    for n in range(3, 11):
        k = 2**n
        p = 2**k+1
        for u in range(1, k):
            check(jac(1-4**u, p) == (-1)**u)
    print('Jacobi reductions', sum(2**n-1 for n in range(3, 11)))
    for n in (3, 4):
        prime_control(n)
    for factors in (((17, 1), (97, 1)), ((17, 2), (113, 1)),
                    ((17, 3), (97, 1)), ((17, 1), (97, 1), (193, 1))):
        aux_control(factors)
