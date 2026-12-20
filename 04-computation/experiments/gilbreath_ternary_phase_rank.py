"""Exact tests of the two ternary predictors and the simultaneous selection."""
from itertools import product, permutations
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError('phase-rank control failed')


def diff(x):
    return [b-a for a, b in zip(x, x[1:])]


def rank(words, p, affine=True):
    # Row reduction on a list of columns.
    basis = {}
    for w in words:
        v = [x % p for x in (diff(w) if affine else w)]
        for i in range(len(v)):
            x = v[i]
            if x:
                if i not in basis:
                    basis[i] = [(a * pow(x, -1, p)) % p for a in v]
                    break
                v = [(a-x*b) % p for a, b in zip(v, basis[i])]
    return len(basis)


def columns(x, h):
    return [x[i:i+len(x)+1-h] for i in range(h)]


def prediction(g, t, lam):
    b = [x*lam**i for i, x in enumerate(diff(g))]
    for _ in range(t-1):
        b = diff(b)
    return b


def test_words():
    total = both = control = 0
    for h, t, n in ((1, 2, 11), (2, 1, 12), (2, 2, 13), (2, 3, 14)):
        for z in product((0, 1), repeat=n):
            total += 1
            relations = []
            for lam in (1, -1):
                b = [prediction(g, t, lam) for g in columns(diff(z), h)]
                if rank(b, 3) == h:
                    break
                poly = next(a for a in product(range(3), repeat=h) if any(a)
                            and all(sum(v*w for v, w in zip(row, a)) % 3 == 0
                                    for row in zip(*(diff(x) for x in b))))
                relations.append(poly)
            if len(relations) == 2:
                both += 1
                # Direct check of (4), including the output lost to differencing.
                c = diff(diff(z))
                for poly in relations:
                    c = [sum(a*b for a, b in zip(row, poly)) % 3
                         for row in zip(*columns(c, h))]
                length = n - 2*h - 2*t + 1
                check(length > 0 and not any(c[:length]))
            inside = z[2*h-2:n-2*t+1-(2*h-2)]
            if len(set(inside)) == 2 and '0'*(2*h+1) in ''.join(map(str, inside)):
                check(len(relations) < 2)
                control += 1
    print("binary words, both deficient, run controls", total, both, control)


def select():
    # Three four-group clusters, first coordinate gauge fixed at zero.
    # At each step try all relative permutations of the ternary basis.
    unit = [[0]+[int(j == i) for j in range(5)] for i in range(5)]
    first = unit[:4]
    count = 0
    for v, w in product(permutations(first), repeat=2):
        xs, ys = [], []
        for x, y in ((first, first), (first, v), (first, w)):
            eligible = [i for i in range(4) if rank(xs+[x[i]], 2) > len(xs)
                        and rank(ys+[y[i]], 3) > len(ys)]
            # For the last step a fifth group is needed in the worst case.
            if len(xs) == 2:
                x, y = list(x)+[unit[4]], list(y)+[unit[4]]
                eligible.append(4)
            check(len(eligible) >= len(x) - 2*len(xs))
            i = eligible[0]
            xs.append(x[i])
            ys.append(y[i])
        check(rank(xs, 2) == rank(ys, 3) == 3)
        count += 1
    print("joint selections", count)


def hostile():
    primes = [x for x in range(3505501, 3505578)
              if all(x % d for d in range(2, isqrt(x)+1))]
    g = [x//2 for x in diff(primes)]
    check(g == [8, 6, 1, 6, 2, 6, 6, 3])
    rows = [g]
    for _ in range(7):
        rows.append(list(map(abs, diff(rows[-1]))))
    i = 0
    winners = []
    for r in rows[::-1]:
        i = max(range(i, min(i+2, len(r))), key=r.__getitem__)
        winners.append(r[i])
    check(winners[::-1] == [6, 4, 4, 4, 3, 3, 3, 2])
    y = rows[3][1:]
    b = prediction(g[1:], 3, 1)
    check(y == [1, 1, 4, 1] and b == [-19, 17, -12, 1])
    e = [v-w for v, w in zip(y, b)]
    check(rank(columns(y, 2), 2) == 2 and rank(columns(y, 2), 3) == 0)
    check(rank(columns(b, 2), 3) == rank(columns(e, 2), 3) == 2)
    before = [x for x in range(3505493, primes[0])
              if all(x % d for d in range(2, isqrt(x)+1))]
    check(before == [3505493])
    longer = [(primes[0]-before[0])//2] + g
    for _ in range(6):
        longer = list(map(abs, diff(longer)))
    check(longer == [2, 1, 3])
    print("consecutive primes", primes)
    print("winners", winners[::-1], "folded", y, "signed", b)


if __name__ == '__main__':
    test_words()
    select()
    hostile()
