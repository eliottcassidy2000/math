"""Finite controls for ternary corrections in folded prime strips."""
from itertools import product
from math import gcd, lcm


def check(ok, *items):
    if not ok:
        raise AssertionError(items)


def linear(row, q, coeff):
    return tuple(sum(a*row[i+q*j] for j, a in enumerate(coeff)) % 3
                 for i in range(len(row)-q*(len(coeff)-1)))


def delta(row, step=1):
    return tuple((a-b) % 3 for a, b in zip(row[step:], row))


def chains():
    windows = bad = 0
    for m in range(2, 15):
        for z in product((0, 1), repeat=m):
            row = z
            p = 1
            for u in range(1, m):
                row = delta(row)
                if u >= 3*p:
                    p *= 3
                if u == 2*p:
                    sums = tuple(a+b+c for a, b, c in zip(z, z[p:], z[2*p:]))
                    check(row == tuple(s % 3 for s in sums))
                    continue
                if u >= 2*p:
                    continue
                d = 1
                while u % (3*d) == 0:
                    d *= 3
                for i in range(len(row)-p):
                    part = row[i:i+p+1:d]
                    check(min(part) != max(part) or part[0] == 0, z, u, i)
                    windows += 1
                for sign in (1, 2):
                    errors = sum(a != sign for a in row)
                    check(errors*(p//d+1) >= len(row)-p)
                    bad += 1
    for p in (1, 3, 9, 27):
        row = ((1,)*p+(0,)*(2*p))*3
        for _ in range(2*p):
            row = delta(row)
        check(set(row) == {1})
    print('chain and counting tests', windows, bad)


def predictions():
    tests = witness = 0
    m = 33
    polys = [(1,)] + [(1, a) for a in (1, 2)]
    polys += [(1, a, b) for a in range(3) for b in (1, 2)]
    words = [tuple(c[j % len(c)] for j in range(m))
             for size in range(1, 5) for c in product((0, 1), repeat=size)]
    for q in (1, 2, 3):
        for u in (2, 3):
            for masks in product(tuple(product((1, -1), repeat=q)), repeat=u-1):
                for z in words:
                    row = delta(z)
                    for sigma in masks:
                        row = tuple((sigma[j % q]*v) % 3
                                    for j, v in enumerate(delta(row)))
                    for P in polys:
                        tests += 1
                        y = linear(row, q, P)
                        if min(y) != max(y):
                            continue
                        witness += 1
                        x = linear(z, q, P)
                        for _ in range(u+1):
                            x = delta(x, q)
                        check(len(x) == m-q*(u+len(P)) and not any(x), q, u, P, z)
    check(0 < witness < tests)
    print('predictions and constant antecedents', tests, witness)


def split():
    total = binary = periodic = 0
    for R, W in ((3, 2), (3, 4), (3, 6), (9, 2)):
        d = gcd(R, W)
        for v in product(range(3), repeat=R):
            for w in product(range(3), repeat=W):
                total += 1
                z = tuple((v[i % R]+w[i % W]) % 3 for i in range(lcm(R, W)))
                if 2 in z:
                    continue
                binary += 1
                for j in range(d):
                    check(len(set(v[j::d])) == 1 or len(set(w[j::d])) == 1)
                if all(z[i] == z[0] for i in range(min(len(z), d+W))):
                    check(all(w[i] == w[(i+d) % W] for i in range(W)))
                    periodic += 1
    print('CRT pairs, binary sums and long runs', total, binary, periodic)


def correction():
    count = 0
    for gaps in product(range(1, 5), repeat=6):
        for signs in product((1, -1), repeat=5):
            a = b = gaps
            contributions = []
            for sign in signs:
                prev = a
                a = tuple(abs(y-x) for x, y in zip(a, a[1:]))
                b = tuple(sign*v % 3 for v in delta(b))
                contributions = [tuple(sign*v % 3 for v in delta(word))
                                 for word in contributions]
                contributions.append(tuple((x-sign*y) % 3 for x, y in zip(a, delta(prev))))
                check(all((x-y-sum(v)) % 3 == 0 for x, y, v in zip(a, b, zip(*contributions))))
                count += 1
    print('integer correction identities', count)


if __name__ == '__main__':
    chains()
    predictions()
    split()
    correction()
