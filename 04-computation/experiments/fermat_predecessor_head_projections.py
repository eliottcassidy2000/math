"""Exact certificates for fermat-predecessor-head-projections.md (Python 3.10+)."""
from math import isqrt, lcm

SHIFTS = (720, 5040, 65520)
TIMES = (360, 2520, 32760)
LIMIT = 6
PREFIXES = {
    "back": [265, 262, 264, 256, 262, 259, 527, 348, 240, 313, 240, 235],
    "forward": [110, 139, 147, 137, 101, 168, 286, 152, 127, 118, 114, 131],
    "high": [3142, 3105, 3193, 3163, 3128, 3226, 3236, 3175, 3172, 3123, 3108, 3060],
}
MIDDLE = {"back": {39: 1, 40: 7}, "forward": {39: 4, 40: 2},
          "high": {38: 1, 39: 2, 43: 1}}


def check(ok, *where):
    if not ok:
        raise AssertionError(where)


def phase(n, p):
    return pow(2, 1 << (n-1), p)


def banks(periods, base):
    groups = [[] for _ in periods]
    for p in range(5, 20000, 2):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        if phase(33, p) != phase(45, p):
            continue
        for level, period in enumerate(periods):
            if pow(base, period, p) == 1:
                groups[level].append(p)
                break
    return groups


def mask(p, a, sq, length):
    # The bit at h tests whether a*h is square modulo p.
    base = sum(1 << h for h in range(p) if a*h % p in sq)
    return base * (((1 << ((length//p+2)*p)) - 1) // ((1 << p)-1))


def indices(word):
    while word:
        yield (word & -word).bit_length() - 1
        word &= word-1


def short_initial(n, first, squares, backward):
    step, length = (72, 729*65536//72) if backward else (24, 43692)
    table = []
    for p in first:
        x = phase(n, p)
        a = step * (x*x+1) % p
        table.append((p, x, pow(a, -1, p), mask(p, a, squares[p], length)))
    x9 = phase(n, 9)
    pi9 = pow(x9*x9+1, -1, 9)
    all_bits = (1 << length) - 1
    for t in ([0] if backward else range(1, 9)):
        for d in (-1, 1):
            for s in (-1, 1):
                for j in range(1, SHIFTS[0], 2):
                    for q8 in ((1, 3, 7) if j == 1 else (1,)):
                        if backward:
                            q9 = -s * pow(2, j, 9) * (x9+d) * pi9 % 9
                            lo = q9 + 9*((q8-q9) % 8)
                        else:
                            lo = 2 + 3*((3*(q8-2)) % 8) - step*(length//2)
                        word = all_bits
                        for p, x, inv, bits in table:
                            const = lo*(x*x+1) + s*9**t*pow(2, j, p)*(x+d)
                            word &= bits >> (const*inv % p)
                            if not word:
                                break
                        for h in indices(word):
                            yield lo+step*h, j, d, s, t


def short_lift(n, states, old, new, primes, squares):
    tests = [(p, phase(n, p), squares[p]) for p in primes]
    for q, j, d, s, t in states:
        for u in range(j, new, old):
            for p, x, sq in tests:
                if (q*(x*x+1)+s*9**t*pow(2, u, p)*(x+d)) % p not in sq:
                    break
            else:
                yield q, u, d, s, t


def high_initial(n, first, squares):
    table = []
    for p in first:
        x = phase(n, p)
        bits = mask(p, 8*(x*x+1), squares[p], 8192)
        seq = [pow(9, t, p) for t in range(lcm(360, 1 << LIMIT))]
        table.append((p, x, pow(x*x+1, -1, p), bits, seq))
    for b in range(1, LIMIT+1):
        step = 1 << (b+3)
        period = lcm(360, 1 << b)
        for s in (-1, 1):
            residues = [((1 << b)+s*pow(9, t, step)) % step for t in range(period)]
            for d in (-1, 1):
                words = [(1 << 8192) - 1] * period
                for p, x, inv, bits, seq in table:
                    z = pow(step, -1, p)
                    c = s*(d*x-1)*inv % p
                    words = [w & (bits >> ((a+c*v)*z % p)) if w else 0
                             for w, a, v in zip(words, residues, seq)]
                for t, word in enumerate(words):
                    for h in indices(word):
                        yield b, s, d, t, residues[t]+step*h


def high_lift(n, states, old, new, primes, squares):
    tests = [(p, phase(n, p), squares[p]) for p in primes]
    for b, s, d, t, q in states:
        for u in range(t, lcm(new, 1 << b), lcm(old, 1 << b)):
            for p, x, sq in tests:
                rhs = q*(x*x+1) + s*pow(9, u, p)*(d*x-1)
                if (rhs * (1 << (b % 2))) % p not in sq:
                    break
            else:
                yield b, s, d, u, q


def verify(n, name, states, primes):
    # Independent Euler tests on every survivor through the middle stage.
    for row in states:
        for p in primes:
            x = phase(n, p)
            if name == "high":
                b, s, d, t, q = row
                v = (q*(x*x+1)+s*pow(9, t, p)*(d*x-1))*pow(2, -b, p)
            else:
                q, j, d, s, t = row
                v = q*(x*x+1)+s*pow(9, t, p)*pow(2, j, p)*(x+d)
            check(pow(v, (p-1)//2, p) != p-1, n, name, row, p)


def jacobi(x, y):
    x %= y
    sign = 1
    while x:
        while x % 2 == 0:
            x //= 2
            if y % 8 in (3, 5):
                sign = -sign
        if x % 4 == y % 4 == 3:
            sign = -sign
        x, y = y % x, x
    return sign if y == 1 else 0


def low():
    tests = {1: [5], 2: [17], 3: [257], 4: [65537],
             5: [641, 6700417], 6: [274177, 67280421310721],
             7: [59649589127497217, 5704689200685129054721],
             8: [1238926361552897], 9: [2424833], 10: [45592577, 6487031809],
             11: [319489, 974849], 12: [114689, 26017793, 63766529]}
    pos = range(5, 1 << 22, 6)
    neg = [q for first in (-7, -13) for q in range(first, -(1 << 22), -24)]
    for e, ds in tests.items():
        for d in ds:
            check(pow(2, 1 << e, d) == d-1)
            pos = [q for q in pos if jacobi(2*q, d) != -1]
            neg = [q for q in neg if jacobi(2*q, d) != -1]
        print("low", e, len(pos), len(neg))
    check(not pos and not neg)


def run():
    low()
    for high in (True, False):
        periods = TIMES if high else SHIFTS
        groups = banks(periods, 9 if high else 2)
        check(list(map(len, groups)) == ([17, 18, 18] if high else [23, 19, 28]))
        squares = {p: {i*i % p for i in range(p)} for bank in groups for p in bank}
        for n in range(33, 45):
            for name in (["high"] if high else ["back", "forward"]):
                if high:
                    states = list(high_initial(n, groups[0], squares))
                    lift = high_lift
                else:
                    states = list(short_initial(n, groups[0], squares, name == "back"))
                    lift = short_lift
                counts = [len(states)]
                for level in (1, 2):
                    states = list(lift(n, states, periods[level-1], periods[level],
                                       groups[level], squares))
                    counts.append(len(states))
                    if level == 1:
                        verify(n, name, states, groups[0]+groups[1])
                        if n == 39:
                            print("middle control", name, states)
                print(n, name, counts)
                check(counts == [PREFIXES[name][n-33], MIDDLE[name].get(n, 0), 0])


if __name__ == "__main__":
    run()
