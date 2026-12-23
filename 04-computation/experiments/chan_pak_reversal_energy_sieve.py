"""Exact checks for reversal energy, digit phases and the upper sieve."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, lcm


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def rev(u, r):
    return int(format(u, '0%db' % r)[::-1], 2)


def P(x):
    if not x:
        return 0
    y = x >> 1
    return P(y) + (x & 1) * (y + y % 2)


def matrix():
    states = {(0, 0)}
    rows = {}
    while states - rows.keys():
        i = (states - rows.keys()).pop()
        a, b = i
        row = {}
        for c, d in product(range(-2, 3), repeat=2):
            s = 2*c-a
            if s == 2*b-d and abs(s) <= 3:
                row[c, d] = comb(6, 3+s)
        rows[i] = row
        states.update(row)
    S = sorted(states)
    check(S == [(-2, 1), (-1, -1), (-1, 2), (0, 0),
                (1, -2), (1, 1), (2, -1)], S)
    D = [[rows[i].get(j, 0) for j in S] for i in S]
    w = (310, 70, 4, 1000, 4, 70, 310)
    for row, x in zip(D, w):
        check(20*sum(a*b for a, b in zip(row, w)) <= 401*x, row)
    check(4*401**3 < 640**3, "nine blocks")
    return D


def hist(r):
    R = [rev(i, r) for i in range(1 << r)]
    return Counter((i+j+k, R[i]+R[j]+R[k])
                   for i, j, k in product(range(1 << r), repeat=3))


def energy():
    D = matrix()
    v = [0, 0, 0, 1, 0, 0, 0]
    for r in range(1, 17):
        v = [sum(x*y for x, y in zip(v, row)) for row in D]
        check(20**r * v[3] <= 401**r, r)
        if r <= 6:
            e = sum(x*x for x in hist(r).values())
            check(e == v[3], (r, e, v[3]))
            check((e == 20**r) == (r < 4), (r, e))
            print("width, energy", r, e)


def blocks():
    for r in range(1, 9):
        N = 1 << r
        for u in range(N):
            R = rev(u, r)
            for x in range(64):
                delta = P(u) + x*R + (x % 2)*(u >= N//2)
                check(P(N*x+u) == P(x)+delta, (r, u, x))
    for q in range(3, 200, 2):
        check(P(2*q+1)-P(2*q)-P(1)+P(0) == q+1, q)
    print("prefix and bounded conductor tests passed")


def mobius(n):
    sign = 1
    for p in range(2, n+1):
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
    return sign


def trace_test(q):
    """Compare the trace expansion before and after parity summation.

    Keep the integers in the trace, omitting the common 2^(-6r).
    Test equality after summing against every translated Ramanujan sum.
    """
    r = q.bit_length()-1
    N = 1 << r
    H = hist(r)
    E = sum(t*t for t in H.values())
    reduced = Counter()
    for (x, y), t in H.items():
        reduced[x % (2*q), y % q] += t
    cells = sum(t*t for t in reduced.values())
    check(E <= cells <= 6*E, (q, E, cells))
    # Build the two-row contractions independently from the terminal states.
    R = [rev(u, r) for u in range(N)]
    M = range(2*q)
    rows = []
    for x in M:
        rows.append({(N*x+u) % (2*q): ((P(N*x+u)-P(x)+3*u*u) % q, R[u])
                     for u in range(N)})
    common = {}
    for i, j in product(M, repeat=2):
        common[i, j] = [
            (rows[i][t][0]-rows[j][t][0], rows[i][t][1]-rows[j][t][1])
            for t in rows[i].keys() & rows[j].keys()]
    all_terms, kept = [0]*q, [0]*q
    for i, j, k in product(M, repeat=3):
        for (a, u), (b, v), (c, w) in product(common[i, j], common[j, k], common[k, i]):
            key = (a+b+c) % q
            all_terms[key] += 1
            if (u+v+w) % q == 0:
                kept[key] += 1
    check(0 < sum(kept) <= sum(all_terms), q)
    check((sum(kept) == sum(all_terms)) == (q < 9), q)
    check(sum(kept) <= 16*q*cells, (q, sum(kept), cells))
    # sum_{b unit} exp(2 pi i b k/q), by inclusion-exclusion.
    ram = [sum(d*mobius(q//d) for d in range(1, q+1)
               if q % d == 0 and x % d == 0) for x in range(q)]
    for a in range(q):
        check(sum((all_terms[i]-kept[i])*ram[(i+a) % q] for i in range(q)) == 0,
              (q, a))
    print("conductor, trace terms, survivors", q, sum(all_terms), sum(kept))


def sieve_weights(s, z):
    D = [e for e in range(1, z+1) if gcd(e, 2*s) == 1 and mobius(e)]
    phi = {e: sum(gcd(e, x) == 1 for x in range(1, e+1)) for e in D}
    G = sum(F(1, phi[e]) for e in D)
    y = {e: F(mobius(e), phi[e])/G for e in D}
    w = {i: i*sum(mobius(e//i)*y[e] for e in D if e % i == 0) for i in D}
    check(w[1] == 1 and all(abs(w[i]) <= F(i, phi[i]) for i in D), (s, z))
    check(all(sum(w[i]/i for i in D if i % e == 0) == y[e] for e in D), (s, z))
    check(sum(w[i]*w[j]/lcm(i, j) for i, j in product(D, repeat=2)) == 1/G, (s, z))
    check(G >= sum(F(1, n) for n in range(1, z+1) if gcd(n, 2*s) == 1), (s, z))


def log_bounds(h, t):
    # log(1+h/t) = 2 arctanh(x). Bound the omitted tail geometrically.
    x = F(h, 2*t+h)
    s = sum(2*x**(2*j+1)/(2*j+1) for j in range(12))
    return (s/h, (s+2*x**25/(1-x*x))/h)


def constants():
    a = log_bounds(29, 91)
    c = log_bounds(91, 557)
    p = log_bounds(9, 41)
    for values, digits in (([80*(x+y) for x, y in zip(a, c)], 89615677),
                           ([40*x for x in p], 88200417)):
        lo, hi = values
        check(0 < digits < lo*10**8 < hi*10**8 < digits+1, digits)
        check(hi < F(16, 17), digits)
        print("relative upper density below", F(digits+1, 10**8))


if __name__ == '__main__':
    energy()
    blocks()
    for q in (3, 5, 7, 9, 11, 15):
        trace_test(q)
    for s in (1, 3, 17, 23, 45):
        for z in (7, 23, 100):
            sieve_weights(s, z)
    constants()
