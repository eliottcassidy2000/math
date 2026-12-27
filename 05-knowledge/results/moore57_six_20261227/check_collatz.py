"""Finite checks for COLLATZ.md, with exact arithmetic and no imports outside stdlib."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm, prod


def require(ok):
    if not ok:
        raise ArithmeticError("check failed")


def paths(n, mask):
    """Little-endian mask on lexicographic pairs, bit 1 means smaller beats larger."""
    edges = {pair if mask >> k & 1 else pair[::-1]
             for k, pair in enumerate(combinations(range(n), 2))}
    return sum(all(edge in edges for edge in zip(p, p[1:]))
               for p in permutations(range(n)))


def v2(x):
    return (x & -x).bit_length() - 1


def stopping(n):
    x = n
    for t in range(500):
        if x == 1:
            return t
        y = 3*x + 1
        x = y >> v2(y)
    raise ArithmeticError(n)


FANO = [tuple((i+j) % 7 for j in (0, 1, 3)) for i in range(7)]


def D(v):
    k = sum(v)
    lines = [sum(v[i] for i in line) for line in FANO]
    return sum(max(6-x, 0) + max(7-k+x, 0) for x in lines)


def read(a, b):
    return next(k for k in range(1, 7) if (2**k*b-3*a-1) % 9 == 0)


def mod9(q):
    return (q.numerator * pow(q.denominator, -1, 9)) % 9


def test_fano():
    require(len({tuple(sorted(pair)) for line in FANO
                 for pair in combinations(line, 2)}) == 21)
    sums = [0, 0]
    count = 0
    for seq in product(range(1, 5), repeat=7):
        value = D(seq)
        require(value >= 91-7*sum(seq))
        for i, weights in enumerate(((4, 2, 1, 1), (32, 16, 8, 7))):
            sums[i] += value * prod(weights[k-1] for k in seq)
        count += 1
    means = (Fraction(sums[0], 8**7), Fraction(sums[1], 63**7))
    require(means == (Fraction(343, 32), Fraction(25444352, 2250423)))
    print(count, "clipped Fano blocks. Means:", *(str(x) for x in means))

    x = z = Fraction(-9589, 139)
    residues = []
    word = [2]*4+[1]*3
    for k in word:
        residues.append(mod9(x))
        y = (3*x+1)/2**k
        require(y.numerator % 2 and y.denominator % 2)
        require(read(mod9(x), mod9(y)) == k)
        x = y
    require(x == z and all(D(word[i:]+word[:i]) == 14 for i in range(7)))
    print("Periodic word, score 14, residues:", residues)
    require([[read(a, b) for b in (1, 8)] for a in (1, 8)] == [[2, 5], [4, 1]])


def test_tournaments():
    for n, h in ((3, 3), (4, 5), (7, 35)):
        mask = 179 if n == 7 else next(m for m in range(1 << (n*(n-1)//2))
                                       if paths(n, m) == h)
        require(paths(n, mask) == h)
        print("order, mask, paths:", n, mask, h)
    count = 0
    for m in range(1, 7):
        t = lcm(6, 2**(2*m-1))
        for s in (-1, 1):
            z = (2+s)*5**t-2
            require(v2(z-s) == 2*m+1)
            for word in product((1, 2), repeat=m):
                x = z
                for k in word:
                    y = 3*x+(2**k-3)*s
                    require(v2(y) == k)
                    x = y >> k
                    require((x-s) % 9 == 0)
                count += 1
    print("All prescribed sign words for both centers, lengths 1 to 6:", count)


if __name__ == "__main__":
    test_tournaments()
    test_fano()
    stops = [stopping(n) for n in range(1, 71, 2)]
    print("Odd starts 1 through 69. Accelerated steps to 1:", *stops)
    require(214**49 < 2**78*71**49)
    print("214^49 < 2^78 * 71^49")
