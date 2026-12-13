"""Verify diamond counts, mixed-prime decoding, and the noncyclic pair."""
from itertools import combinations, product
from math import comb, prod

from elliptic_moore_covers import signed_metric


def paley(p):
    jumps = {i*i % p for i in range(1, p)}
    return [[(j-i) % p in jumps for j in range(p)] for i in range(p)]


def substitute(outer, children):
    h = len(children[0])
    vertices = list(product(range(len(outer)), range(h)))
    return [[outer[u][v] if u != v else children[u][i][j]
             for v, j in vertices] for u, i in vertices]


def count_diamonds(adj):
    count = 0
    for four in combinations(range(len(adj)), 4):
        scores = sorted(sum(adj[i][j] for j in four) for i in four)
        count += scores in ([0, 2, 2, 2], [1, 1, 1, 3])
    return count


def encode(factors):
    n, a = 1, 0
    for p in reversed(factors):
        a += p*(p-1)*n**3
        n *= p
    numerator = 2*comb(n, 2)**2 - 4*comb(n, 4) - n*a
    assert numerator % 32 == 0
    return n, numerator//32


def decode(n, diamonds):
    trace = 2*comb(n, 2)**2 - 4*comb(n, 4) - 32*diamonds
    assert trace % n == 0
    a = trace//n
    factors = []
    while n > 1:
        p = n**3//a - 1
        assert p >= 3 and n % p == 0
        n //= p
        a -= p*(p-1)*n**3
        factors.append(p)
    assert a == 0
    return tuple(factors)


def check_pair():
    tri, seven = paley(3), paley(7)
    u = substitute(tri, [seven]*3)
    v = substitute(seven, [tri]*7)
    assert (count_diamonds(u), count_diamonds(v)) == (630, 1260)
    traces = []
    for marked in ((0, 1, 2), (0, 1, 3)):
        adj = substitute(seven, [u if i in marked else v for i in range(7)])
        metric = signed_metric(adj)
        for i, j in combinations(range(147), 2):
            if i//21 == j//21:
                assert abs(metric[i][j]) <= 10
            else:
                assert abs(metric[i][j]) == 42
        traces.append(sum((147-4*abs(metric[i][j]))**2 if i != j else 146**2
                          for i in range(147) for j in range(147)))
    assert traces[0] == traces[1]
    assert sorted(sum(seven[i][j] for j in (0, 1, 2)) for i in (0, 1, 2)) == [0, 1, 2]
    assert sorted(sum(seven[i][j] for j in (0, 1, 3)) for i in (0, 1, 3)) == [1, 1, 1]


if __name__ == "__main__":
    check_pair()
    keys = set()
    for length in range(7):
        for factors in product((3, 7, 11, 19), repeat=length):
            n, diamonds = encode(factors)
            assert n == prod(factors) and decode(n, diamonds) == factors
            assert (n, diamonds) not in keys
            keys.add((n, diamonds))
    print("Direct diamond counts 630 and 1260; both 147-vertex metrics and traces agree as specified.")
    print("Two-integer encodings verified:", len(keys))
