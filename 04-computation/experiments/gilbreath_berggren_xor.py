"""Dyadic Berggren readings, independent sign witnesses and two prime windows."""
from itertools import product
from math import comb, isqrt


def reads(a, b, modulus):
    # m = 2a, n = 2b-1. Signed polynomial extension of the child statistics.
    left = (2*a-b+1)*a
    middle = (2*a+b)*a
    right = (a+2*b-1)*b
    return tuple(v % modulus for v in (left, middle, right))


def triangle(top, k):
    data = [tuple(z % (2 << k) for z in top)]
    signs = []
    row = top[:]
    while len(row) > 1:
        marks = []
        directions = []
        for x, y in zip(row, row[1:]):
            directions.append((x > y)-(x < y))
            if (x ^ y) & 1:
                m, n = (y, x) if x & 1 else (x, y)
                marks.append(reads(m//2, (n+1)//2, 1 << k))
            else:
                marks.append(None)
        signs.append(tuple(directions))
        data.append(tuple(marks))
        row = [abs(x-y) for x, y in zip(row, row[1:])]
    return tuple(data), signs, row[0]


def check_chart():
    for k in range(1, 9):
        modulus = 1 << k
        states = set()
        for a, b in product(range(modulus), repeat=2):
            x, y, z = reads(a, b, modulus)
            states.add(((x+y) % modulus, (y-z) % modulus))
            if k == 1:
                mask = 7-x-2*z-4*y
                m, n = 2*a, 3-2*b
                assert (mask == 7) == (abs(m-n) == 3)
                assert (mask == 3) == (m > n)
        assert len(states) == modulus**2


def witness(parities, t, eps, k):
    base = 2 << k
    jumps = [base*3**i for i in range(len(eps))]
    # Positive start with the prescribed parity.
    y = [sum(jumps)+len(eps)+2]
    y[0] += (y[0] ^ parities[t-1][0]) & 1
    for n, s in zip(jumps, eps):
        y.append(y[-1]+s*n+1)
    for j in range(t-2, -1, -1):
        old, y = y, [2+parities[j][0]]
        for a in old:
            y.append(y[-1]+a)
    assert min(y) > 0 and [v % 2 for v in y] == parities[0]
    return y


def check_signs():
    total = 0
    for height in range(1, 9):
        costs = []
        for tape in product((0, 1), repeat=height+1):
            p = [list(tape)]
            while len(p[-1]) > 1:
                p.append([a ^ b for a, b in zip(p[-1], p[-1][1:])])
            t = max((j for j, row in enumerate(p) if any(row)), default=0)
            if not t:
                costs.append(0)
                continue
            r = height-t
            active = [i for i in range(r+1) if comb(r, i) % 2]
            costs.append(len(active))
            assert len(active) == 1 << r.bit_count()
            for k in (1, 4):
                reference = None
                for eps in product((-1, 1), repeat=r+1):
                    data, signs, out = triangle(witness(p, t, eps, k), k)
                    total += 1
                    assert signs[t-1] == tuple(-s for s in eps)
                    other = signs[:t-1]+signs[t:]
                    bit = sum(eps[i] == -1 for i in active) % 2
                    key = data, other, (out-2*bit) % 4
                    if reference is None:
                        reference = key
                    assert key == reference
        assert max(costs) == 1 << (height.bit_length()-1)
        assert sum(costs) == sum(2**(height-r+r.bit_count()) for r in range(height))
    print("Independent sign realizations", total)


def check_primes():
    def window(start, end):
        primes = [j for j in range(start, end+1)
                  if all(j % d for d in range(2, isqrt(j)+1))]
        assert len(primes) == 7
        return triangle([(v-u)//2 for u, v in zip(primes, primes[1:])], 1)

    x, sx, a = window(1637, 1697)
    y, sy, b = window(18289, 18341)
    assert x == y and sx[:-1] == sy[:-1] and (a, b) == (3, 1)
    print("Consecutive prime examples", a, b)


if __name__ == "__main__":
    check_chart()
    check_signs()
    check_primes()
