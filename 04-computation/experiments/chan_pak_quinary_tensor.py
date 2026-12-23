"""Finite arithmetic for five-way equality in the paired Chan-Pak join."""
from itertools import combinations, permutations, product
from math import gcd, prod
from subprocess import check_output

from chan_pak_zero_fiber import profile
from chan_pak_golden_quintic_twins import check_blocks
from chan_pak_paired_central import validate


def rank_mod(rows, p):
    a = [list(row) for row in rows]
    r = 0
    for j in range(len(a[0])):
        pivot = next((k for k in range(r, len(a)) if a[k][j] % p), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        inv = pow(a[r][j], -1, p)
        a[r] = [x*inv % p for x in a[r]]
        for k in range(len(a)):
            if k != r:
                a[k] = [(x-a[k][j]*y) % p for x, y in zip(a[k], a[r])]
        r += 1
    return r


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def compare():
    digits = range(5)
    edges = list(combinations(digits, 2))
    def observation(edge, i, j):
        x = [(t == i) ^ (t == j) for t in digits]
        return (sum(x[t] for t in digits if t not in edge) + x[edge[0]]*x[edge[1]]) % 2

    matrix = [[observation(e, i, j) for i, j in edges] for e in edges]
    assert all(not observation(e, i, i) for e in edges for i in digits)
    assert matrix == [[int(bool(set(e) & set(f))) for f in edges] for e in edges]
    assert [rank_mod(matrix, p) for p in [2, 3, 5, 7]] == [6, 10, 10, 9]
    # Fourteen times the inverse over the rationals.
    inv = [[-14*(e == f)+7*len(set(e) & set(f))-4 for f in edges] for e in edges]
    for i, j in product(range(10), repeat=2):
        assert dot(matrix[i], inv[j]) == 14*(i == j)

    # Recover joint equality with denominator 49, including the constant tests.
    tests = [[1]*11] + [[0]+row for row in matrix]
    assert [rank_mod(tests, p) for p in [2, 7]] == [7, 10]
    dual = [7]+[-1]*10
    for i, j in product(range(11), repeat=2):
        z = sum(dual[a]*dual[b]*tests[a][i]*tests[b][j]
                for a, b in product(range(11), repeat=2))
        assert z == 49*(i == j == 0)

    cycles = set()
    for a in permutations(digits):
        if sum(x > y for j, x in enumerate(a) for y in a[j+1:]) % 2:
            continue
        pairs = {tuple(sorted((a[j-1], a[j]))) for j in digits}
        cycles.add(tuple(1 if e in pairs else -1 for e in edges))
    assert len(cycles) == 6
    for u, v in product(cycles, repeat=2):
        assert dot(u, v) == (10 if u == v else -2)
    for u in cycles:
        assert [dot(r, u) for r in matrix] == [-x for x in u]
    # Identity for all masses, via its bilinear coefficients.
    for i, j in product(range(10), repeat=2):
        z = sum(s[i]*s[j] for s in cycles)
        overlap = len(set(edges[i]) & set(edges[j]))
        assert 60*(i == j)-6 == 20*overlap-16+5*z
    print("ten comparisons, Smith primes, six cycle rows and exact energy identity OK")


def example():
    # Set the multiplicity to one for this finite probe.
    p = 18276431013461565775973
    a, b = 2629*1075, 1324672*434176
    u, v = 262841, 120899
    h, k = profile(u)
    g, f = profile(v)
    assert (h, k, g, f) == (232811, 621439472, 89681, 157023296)
    assert check_output(['gp', '-fq'], input=f'print(isprime({p}) && isprime({h}) && isprime({g}))\n',
                        text=True).strip() == '1'
    assert u**4 <= p <= (2*u)**4 and 8*u <= 10*h <= 9*u
    assert gcd(h*u, prod([3,5,7,11,13,17,19,23,37,43,53,61,79,131,239])) == 1
    assert gcd(k*f, 5*7*11*43*239) == 1
    assert a*h*g + b*u*v == p
    assert 0 <= (4*b*u+3*a*h)*v-4*p
    assert 100*b*u*((4*b*u+3*a*h)*v-4*p) <= 4*p*a*h
    assert gcd(v, 7*a*h) == gcd(g,v) == gcd(u,h) == 1
    # Transfer every piece, in both resolutions, in the two lanes.
    for c, x, y, z, t in [(1,1,16,2629,41396),(7,77,1048,239,4424)]:
        images = set()
        for twin in [[(5,32),(43,424)],[(1,2),(215,6784)]]:
            letters = [(5,32)] + twin
            for bits in product([0,1], repeat=len(letters)):
                x1, y1, z1, t1 = x, y, z, t
                for (a1, b1), side in zip(letters,bits):
                    if side:
                        x1, y1 = a1*x1, b1*y1
                    else:
                        z1, t1 = a1*z1, b1*t1
                args = (h*x1,u*y1,g*z1,v*t1)
                assert gcd(*args[:2]) == gcd(*args[2:]) == 1
                assert gcd(args[0],k*y1) == gcd(args[2],f*t1) == 1
                assert args[0]*args[2] + 2*args[1]*args[3] == c*p
                images.add(args)
        assert len(images) == 10
        print("height", c*p, "distinct ordered pairs",len(images))


if __name__ == '__main__':
    validate()
    check_blocks()
    compare()
    example()
