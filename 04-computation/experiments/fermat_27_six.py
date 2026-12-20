"""A single six-point run of 27 gives fixed-rank tests. Requires PARI/GP."""
from functools import lru_cache, reduce
from itertools import combinations
from math import gcd, prod
from operator import xor

from fermat_collatz_minor_paths import odd_step, build
from fermat_height_labels import certificate_run, check, odd_sign, rank, dot
from fermat_partial_height import FACTORS, certify


def trajectory(x, length=None):
    terms = []
    while len(terms) != length:
        if length is None:
            if x == 1:
                break
            check(x not in terms and len(terms) < 1000)
        terms.append(x)
        x = odd_step(x)
    return tuple(terms)


def xor_subset(words, mask):
    return reduce(xor, (w for i, w in enumerate(words) if mask >> i & 1), 0)


def row_words(columns, size):
    return [sum(((x >> i) & 1) << j for j, x in enumerate(columns))
            for i in range(size)]


def main():
    facts = certificate_run()
    certify()
    all_ps = {**facts, **FACTORS}
    goal = {n: len(ps) - (n in facts) for n, ps in all_ps.items()}
    check(len(goal) == 26 and max(goal.values()) == goal[12] == 6)
    anchor = {n: sum(odd_sign(3, p) << i for i, p in enumerate(ps))
              for n, ps in all_ps.items()}

    @lru_cache(None)
    def column(n, t):
        check(t > 0 and t & 1)
        a = 1 + pow(2, 1 << n, t)
        if gcd(a, t) != 1:
            return None
        # Since P=1 mod 4, Jacobi(t/P) equals Jacobi(P/t).
        j = odd_sign(a, t)
        v = sum(odd_sign(t, p) << i for i, p in enumerate(all_ps[n]))
        return v ^ (j * anchor[n])

    def score(n, block):
        cols = [column(n, t) for t in block]
        return -1 if None in cols else rank(cols)

    def misses(block):
        return [n for n in all_ps if score(n, block) != goal[n]]

    path = trajectory(27)
    block = path[23:29]
    check(len(path) == 41)
    check(block == (319, 479, 719, 1079, 1619, 2429))
    check(block == tuple(5 * 2**(6-i) * 3**i - 1 for i in range(6)))
    check([i for i in range(len(path)-5) if not misses(path[i:i+6])] == [23])
    check(all(misses(trajectory(i)) for i in range(1, 27, 2)))
    check(next(x for x in range(1, 320, 2) if not misses(trajectory(x, 6))) == 79)
    check([misses(trajectory(x, 6)) for x in range(63, 320, 64)] ==
          [[11], [12, 29, 30], [9, 12, 13, 15, 30], [12, 13, 15], []])
    check([n for n in all_ps if score(n, path[3:7]) == 0] == [14])
    check(score(12, path[3:7]) == 4)
    check(all(column(n, x) is not None for x in path for n in all_ps))
    def cover(terms):
        return all(score(n, terms) > 0 for n in all_ps)

    check(not any(cover([x]) for x in path))
    check([pair for pair in combinations(path, 2) if cover(pair)] ==
          [(107, 167), (107, 283), (2429, 2051)])
    print("seed 27, unique window", block)
    for n, ps in facts.items():
        hit = build(ps)
        gram = [sum(hit(x,y) << j for j,y in enumerate(block)) for x in block]
        check(rank(gram) == goal[n])

    for n, ps in FACTORS.items():
        cols = [column(n, t) for t in block]
        rows = row_words(cols, len(ps))
        coefs = []
        for p in ps:
            R, rem = divmod(1 + pow(2, 1 << n, p*p), p)
            check(rem == 0 and 0 < R < p)
            coefs.append(next(c for c in range(1, 11) if odd_sign(1+c*R, p)))
        x = min((i for i in range(64) if xor_subset(cols, i) == anchor[n]),
                key=lambda i: (i.bit_count(), i))
        # All possible rank-one corrections v=d+Gx obey v dot x = 0.
        for v in range(64):
            if not dot(v, x):
                adjusted = [w ^ (((anchor[n] >> i) & 1)*v)
                            for i, w in enumerate(rows)]
                check(rank(adjusted) == len(ps))
        if n == 12:
            check(coefs == [3, 1, 6, 1, 1, 2])
            check(rows == [45, 57, 24, 1, 60, 35] and x == 55)
            check(prod(t for i,t in enumerate(block) if x >> i & 1)
                  == 432045464527369)
        print(n, "axis coefficients", coefs, "twist mask", x, "S rows", rows)


if __name__ == "__main__":
    main()
