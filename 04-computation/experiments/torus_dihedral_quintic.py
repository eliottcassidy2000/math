"""Finite checks for the golden barycentre formulas. Standard library only."""

from collections import Counter
from itertools import combinations, product
from math import gcd


def check(test):
    if not test:
        raise ArithmeticError("failed golden tensor certificate")


# a + b alpha, with alpha^2 = 3 alpha - 1
def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c + 3*b*d


def power(j):
    x = (1, 0)
    for _ in range(abs(j)):
        x = mul(x, (0, 1) if j > 0 else (3, -1))
    return x


def scale(j, x):
    return j*x[0], j*x[1]


def check_tensor(k, t):
    # Coefficients after multiplying by 5^floor(k/2).
    weights = []
    for s in range(k+1):
        a, b = power(k-s-t)
        weights.append((-1)**s * (b if k % 2 else 2*a + 3*b))
    den = 5**(k//2)
    check(gcd(den, *weights) == 1)
    # Independent Laurent expansion using X_i = w_i + 1/w_i and
    # A_i = alpha/w_i + w_i/alpha, w_i = z_i^r.
    for signs in product((-1, 1), repeat=k):
        a = b = 0
        for mask in product((0, 1), repeat=k):
            exponent = -sum(x*y for x, y in zip(signs, mask))
            x, y = scale(weights[sum(mask)], power(exponent))
            a += x
            b += y
        expect = power(-signs[0]*t) if len(set(signs)) == 1 else (0, 0)
        check((a, b) == scale(den, expect))
    if k == 3:
        check(weights == ([3, -1, 0, 1] if t == 1 else [1, 0, -1, 3]))
        for s, value in enumerate(weights):
            b = s if t == 1 else k-s
            check(2*value == 2**(k-b)*(-1)**b + (b == k) - 2*(-1)**b)
    return weights


def check_tower():
    for s in range(1, 10):
        n = 2**s
        fermat = 2**(n//2) + 1
        check(pow(2, n//2, fermat) == fermat - 1)
        check(pow(2, n, fermat) == 1)
    # All ordered triples including repetitions, through 32 labels.
    total = 0
    for n in (2, 4, 8, 16, 32):
        for tri in product(range(n), repeat=3):
            i = sum(tri)*pow(3, -1, n) % n
            check((3*i - sum(tri)) % n == 0)
            if n > 2:
                m = n//2
                check(i % m == sum(j % m for j in tri)*pow(3, -1, m) % m)
            total += 1
    return total


def check_petersen():
    check([i for i in range(3) if (3*i-sum(range(3))) % 3 == 0] == [0, 1, 2])
    check(all((3*i-1) % 3 for i in range(3)))
    vertices = set(range(5))
    pairs = list(combinations(vertices, 2))
    child = {}
    for edge in pairs:
        tri = vertices.difference(edge)
        c = 2*sum(tri) % 5
        check(c == 3*sum(edge) % 5 and c in tri)
        child[edge] = c
    check(Counter(child.values()) == Counter({i: 2 for i in vertices}))
    check(child[(0, 4)] == 2)
    adj = {e: {f for f in pairs if not set(e).intersection(f)} for e in pairs}
    def step(e):
        return min(e[1]-e[0], 5-e[1]+e[0])
    for e in pairs:
        check(len(adj[e]) == 3)
        for f in adj[e]:
            check((step(e) != step(f)) == (child[e] == child[f]))
        for f in pairs:
            check(len(adj[e] & adj[f]) == 2*(e == f) + 1 - (f in adj[e]))
    return len(pairs), sum(map(len, adj.values()))//2


def main():
    print("tensor k=2,3", [check_tensor(2, 1), check_tensor(3, 1), check_tensor(3, 2)])
    cases = set()
    for n in range(3, 66):
        for k in range(2, 9):
            if gcd(k, n) == 1:
                r = pow(k, -1, n)
                check(r != n-r)
                cases.add((k, (k*r-1)//n))
    for k, t in sorted(cases):
        check_tensor(k, t)
    print("Laurent checks for n=3..65 and k=2..8, distinct (k,t)", len(cases))
    print("dyadic triples through 32", check_tower())
    print("Petersen vertices, edges", *check_petersen())


if __name__ == "__main__":
    main()
