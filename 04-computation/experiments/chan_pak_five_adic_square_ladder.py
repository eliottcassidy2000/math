"""Exact checks for the five-adic Hamiltonian families. Standard library only."""

from fractions import Fraction
from itertools import permutations
from math import comb, factorial


def check(ok):
    if not ok:
        raise ArithmeticError("exact check failed")


def path_count(word):
    apex = len(word)

    def wins(i, j):
        if i == apex:
            return word[j] == "1"
        if j == apex:
            return word[i] == "0"
        return i < j

    return sum(all(wins(i, j) for i, j in zip(p, p[1:]))
               for p in permutations(range(apex + 1)))


def chain(d):
    total = 0
    d //= 4
    while d:
        total += d
        d //= 5
    return total


def jump(h):
    return chain((h+1)//2) - chain((h-1)//2)


def valuation_five(x):
    check(x > 0)
    v = 0
    while x % 5 == 0:
        v += 1
        x //= 5
    return v


def bridge(m, q, r, s, confined):
    a = (m*q - 1)//2
    b = a + 1
    u = r*r*q - a
    v = r*r*q - b
    check(u+v == s*s*q and len({a, b, u, v}) == 4)
    check(min(u, v) > 0 and (max(u, v) < b) == confined)


def transform(coeff):
    out = [0] * len(coeff)
    row = [1]
    for c in coeff:
        for i, t in enumerate(row):
            out[i] += c*t
        row = [0] + [row[j-1] + j*row[j] for j in range(1, len(row))] + [1]
    return out


def star(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for h, y in enumerate(b):
            for i in range(min(j, h)+1):
                out[j+h-i] += x*y*comb(j, i)*comb(h, i)*factorial(i)
    return out


def families():
    for j in range(100):
        h = 7*3**j
        check(jump(h) == int(j % 2 == 0))
        if j == 0:
            bridge(7, 1, 4, 5, False)
        elif j % 2 == 0:
            bridge(7, 3**j, 2, 1, True)
    for word, m, r, s in (("11000", 23, 4, 3), ("101010", 31, 4, 1), ("1001100", 63, 6, 3)):
        check(path_count(word) == m)
        f = [1, (m-1)//2]
        js = []
        for k in range(64):
            q = 9**k
            h = m*q
            js.append(jump(h))
            check(js[-1] == 1 + valuation_five(h+1))
            if m != 31:
                check(js[-1] == 1)
            if m == 31 and k == 0:
                bridge(m, q, 10, 13, False)
                check(not any(t*t > 16 and (t*t - 15)+(t*t - 16) == u*u
                              for t in range(4, 6) for u in range(1, 6)))
            else:
                bridge(m, q, r, s, True)
            if k < 10:
                d = 2*k
                coeff = [comb(d, i) for i in range(d+1)]
                expected = [a + (m-1)//2*b for a, b in zip(coeff+[0], [0]+coeff)]
                check(f == transform(expected))
                b0, b1, b2, b3 = (f + [0]*4)[:4]
                check(b0 + 2*(b1+b2) == h)
                check(b0 + 3*b1 + 6*(b2+b3) == (1+3*((m-1)//2))*16**k)
                f = star(f, [1, 3, 1])
            check(divmod(9*h, 2*h+1) == (4, h-4))
            check(divmod(9*h, 2*h+3) == (4, h-12))
        print("apex", word, "count", m, "first jumps", js[:6])
    for h in range(1, 600, 2):
        for c in range((h+1)//2):
            x = 2*c+1
            check(divmod(x*h, 2*h+1) == (c, h-c))
            check(x*h // (2*h+3) == c - int(3*c > h))


def lift():
    roots = []
    for r in range(1, 7):
        p = 5**r
        period = 2*5**(r-1)
        hits = [k for k in range(period) if (31*pow(9, k, p)+1) % p == 0]
        check(len(hits) == 1)
        if roots:
            check(hits[0] % (period//5) == roots[-1])
        roots.append(hits[0])
    print("indices for jumps at least 2 through 7", roots)


def constants():
    # Machin's identity, with alternating series bounds.
    def trunc(x, n):
        return sum(Fraction((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(n))

    check(Fraction(314, 100) < 16*trunc(5, 4)-4*trunc(239, 5))
    check(16*trunc(5, 5)-4*trunc(239, 4) < Fraction(315, 100))
    low = sum(Fraction(1, factorial(j)) for j in range(9))
    check(Fraction(2718, 1000) < low < low + Fraction(2, factorial(9)) < Fraction(2719, 1000))
    check(314**271 > 22**100*100**271 and 315**272 < 23**100*100**272)
    check(2718**314 > 23**100*1000**314 and 2719**315 < 24**100*1000**315)


if __name__ == "__main__":
    families()
    lift()
    constants()
