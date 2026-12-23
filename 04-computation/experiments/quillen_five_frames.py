"""Finite checks for research/quillen-five-frames-and-binary-matrix-ranks.md."""
from itertools import product
from math import factorial


def v5(n):
    assert n > 0
    k = 0
    while n % 5 == 0:
        n //= 5
        k += 1
    return k


def count(d):
    return d // 4 + v5(factorial(d // 4))


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def rank_chain(a, b, k):
    return count(k) + count(a-k) + count(b-k) if k else 0


def check_charts():
    for a, b in product(range(1, 4), repeat=2):
        for k in range(1, min(a, b)+1):
            chart = []
            for word in range(1 << (a*b)):
                rows = [(word >> (b*i)) & ((1 << b)-1) for i in range(a)]
                corner = [x & ((1 << k)-1) for x in rows[:k]]
                if rank(rows) == k and rank(corner) == k:
                    chart.append(word)
            assert rank(chart) == a*b


def graph(d):
    r, b = divmod(d, 4)
    n = 1 << d
    directions = [1 << i for i in range(d)] + [15 << (4*i) for i in range(r)]
    support = directions + ([0] if len(directions) % 2 else [])
    rows = [sum(1 << (x ^ s) for s in support) for x in range(n)]
    assert all((rows[0] & row).bit_count() % 2 == 0 for row in rows)
    assert 2*rank(rows) == n - (4**r if b == 0 else 0)
    # Translations and all adjacent swaps generating each permutation group.
    indices = list(range(len(directions)))
    perms = []
    for block in [list(range(4*i, 4*i+4)) + [d+i] for i in range(r)] + [list(range(4*r, d))]:
        for i, j in zip(block, block[1:]):
            p = indices.copy()
            p[i], p[j] = p[j], p[i]
            perms.append(p)
    for i in range(r-1):
        p = indices.copy()
        for j, k in [(4*i+h, 4*i+4+h) for h in range(4)] + [(d+i, d+i+1)]:
            p[j], p[k] = p[k], p[j]
        perms.append(p)
    maps = [[x ^ (1 << i) for x in range(n)] for i in range(d)]
    for perm in perms:
        image = [0]
        for i in perm[:d]:
            image += [x ^ directions[i] for x in image]
        maps.append(image)
    for g in maps:
        assert {g[0] ^ g[s] for s in directions} == set(directions)
        flips = sum(g[x] > g[x ^ s] for x in range(n) for s in directions if x < x ^ s)
        assert flips % 2 == 0


if __name__ == "__main__":
    total = 0
    for d in range(1, 257):
        total += v5(2**d-1)
        assert total == count(d)
    check_charts()
    for d, expected in [(4, [0, 0, 0, 0, 1]), (5, [0, 2, 0, 0, 1, 1]),
                        (8, [0, 2, 2, 2, 3, 1, 1, 1, 2])]:
        assert [rank_chain(d, d, k) for k in range(d+1)] == expected
    for d in range(2, 9):
        graph(d)
    print("OK: c(31), c(32) =", count(31), count(32), "| charts up to 3x3 | X_2 through X_8")
