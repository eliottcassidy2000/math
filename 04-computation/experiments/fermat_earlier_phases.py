"""Exact checks for earlier Fermat factors and signed-weight phases.

Run with python3 -B 04-computation/experiments/fermat_earlier_phases.py
from the repository root. No external packages are needed.
"""
from itertools import combinations, product
from math import gcd, isqrt, prod


def check(condition):
    if not condition:
        raise AssertionError("phase check failed")


def v2(n):
    if not n:
        raise ValueError("valuation of zero")
    return (n & -n).bit_length()-1


def phase_code(a, m):
    return (pow(a, m//2, 2*m*m)-1)//(2*m)


def parity(x, p):
    return ((x % p-1) ^ (3*x % p-1)).bit_count() % 2


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def pack(bits):
    return sum(x << i for i, x in enumerate(bits))


def rotations(word, length):
    z = word | (word << length)
    mask = (1 << length)-1
    for j in range(length):
        yield (z >> j) & mask


def matrix_rank(p, N, marks):
    m = len(marks)
    length = N//m
    powers = [pow(3, m*j, p) for j in range(length)]
    words = [[pack(parity(a*b*g, p) for g in powers) for b in marks] for a in marks]
    rows = (sum(x << (i*length) for i, x in enumerate(parts))
            for arcs in words for parts in zip(*(rotations(w, length) for w in arcs)))
    return rank(rows)


def inspect_prime(n, h, r, marks):
    k, m = 2**n, 2**r
    p = 2**k+1
    N = (p-1)//(2*k)
    length = N//m
    phase = {}
    x = 1
    for i in range(N):
        y = x
        for _ in range(2*k):
            phase[y] = i
            y = (2*y) % p
        x = 3*x % p
    check(len(phase) == p-1)
    numbers = [prod((2**(2**j)+1)**e for j, e in enumerate(es))
               for es in product(range(4), repeat=h)]
    for a in numbers:
        c = phase_code(a, m)
        check(pow(a, (p-1)//m, p) == pow(2, -(2*k//m)*c, p))
        check(phase[a % p]*phase_code(3, m) % m == c)
    check(len({phase[a] % m for a in marks}) == m)
    traces = [pack(parity(a*pow(3, j, p), p) for j in range(N)) for a in marks]
    for i, j in combinations(range(m), 2):
        d = v2(marks[i]**2-marks[j]**2)-3
        check(d < r and rank(rotations(traces[i]^traces[j], N)) == N-2**d)
    sampled = pack(sum((w >> (j*m)) & 1 for w in traces) % 2 for j in range(length))
    result = rank(rotations(sampled, length)), matrix_rank(p, N, marks)
    check(result == (length, N))
    print("P, h, r, label checks, aggregate + matrix ranks", p, h, r, len(numbers), result)
    if n == 3:
        check((phase[13], phase[3], phase[45]) == (10, 1, 9))
        bad = matrix_rank(p, N, [3, 45, 15, 9])
        one = [parity(5*pow(3, 4*j, p), p) for j in range(length)]
        check(one == [0, 1, 0, 1] and bad < N)
        print("hostile:", one, "duplicated phase rank", bad)
        for a in marks:
            z = 1+(4**(N+1))*a
            for j in range(N):
                check(parity(z-1, p) == parity(a*3**j, p))
                check(v2(3*z+1) == 2)
                z = (3*z+1)//4


def cocycle():
    def e(s, j, a):
        return a-1-(a*j)//s
    tests = 0
    for s in (8, 16, 32, 64, 128):
        for j in range(1, s, 2):
            for a in range(-1, 18, 2):
                ea = e(s, j, a)
                descent = 2*ea + int((a*j) % s < s//2) - a*int(j < s//2)
                check(descent == e(s//2, j % (s//2), a))
                for b in range(-1, 18, 2):
                    check(e(s, j, a*b) == b*ea + e(s, (a*j) % s, b))
                    tests += 1
    print("cocycle coefficient checks", tests)


def main():
    cocycle()
    marks = [3, 5, 15, 9]
    inspect_prime(3, 2, 2, marks)
    inspect_prime(4, 2, 2, marks)
    inspect_prime(4, 3, 2, marks)
    inspect_prime(4, 2, 3, [3**i for i in range(8)])
    P = 2**32+1
    order = 11167360
    check(pow(3, order, P) == 1)
    check(order == 128*5*17449 and all(17449 % d for d in range(2, isqrt(17449)+1)))
    check(all(pow(3, order//d, P) != 1 for d in (2, 5, 17449)))
    for m in (4, 8, 16):
        check(order//gcd(order, m) < (P-1)//(128*m))
    print("F5 sampled periods", [order//gcd(order, m) for m in (4, 8, 16)])
    valuations = [v2(phase_code(a, 2**29)) for a in (5, 17, 257, 65537)]
    check(valuations == [0, 2, 6, 14])
    print("F33 formal basis valuations", valuations)


if __name__ == "__main__":
    main()

