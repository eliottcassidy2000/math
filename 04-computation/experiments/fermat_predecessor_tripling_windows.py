"""Exact local filters for fermat-predecessor-tripling-windows.md."""
from math import isqrt
from operator import and_

PERIODS = (720, 5040, 65520)
BOUND = 256
EXPECTED = [(3590, 0), (2956, 2), (3282, 2), (3295, 2), (3651, 3), (2857, 1),
            (4373, 4), (3413, 3), (3217, 3), (3077, 0), (3712, 3), (2705, 4)]


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def banks():
    levels = [[] for _ in PERIODS]
    for p in range(5, 20000, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        for level, period in enumerate(PERIODS):
            if pow(2, period, p) == pow(3, period, p) == 1:
                levels[level].append(p)
                break
    check([len(ps) for ps in levels] == [15, 16, 20])
    for period in PERIODS:
        check(pow(2, 32, period) == pow(2, 44, period))
    return levels


def start_table(p):
    """Index by square sign of B, qA/B mod p, t. Bit j tests qA+B*2^j*9^t."""
    period = PERIODS[0]
    squares = {i*i % p for i in range(p)}
    powers = [pow(2, j, p) for j in range(period)]
    inverses = [pow(9, -t, p) for t in range(period // 2)]
    table = []
    for choice in (False, True):
        allowed = squares if choice else (set(range(p)) - squares) | {0}
        rows = [sum(1 << j for j, x in enumerate(powers) if (x+h) % p in allowed)
                for h in range(p)]
        table.append([[rows[a * inv % p] for inv in inverses] for a in range(p)])
    return table


def candidates(n, lookups, square2, square3):
    period = PERIODS[0]
    half = period // 2
    states = []
    for delta in (-1, 1):
        for sign in (-1, 1):
            setup = []
            for p in reversed(lookups):
                x = pow(2, 1 << (n - 1), p)
                b = sign * (x + delta) % p
                if b == 0:
                    fixed = [[(1 << period) - 1 if pow(h, (p-1)//2, p) != p-1
                              else 0] * half for h in range(p)]
                    setup.append((p, (x*x + 1) % p, fixed))
                else:
                    a = (x*x + 1) * pow(b, -1, p) % p
                    setup.append((p, a, lookups[p][pow(b, (p-1)//2, p) == 1]))
            for q in range(-BOUND, 2*BOUND + 1):
                if q == 0:
                    continue
                size = half if 2*q % 6561 in square3 else 4
                width = period if q % 1024 in square2 else 10
                valid = [(1 << width) - 1] * size
                for p, a, tables in setup:
                    valid = list(map(and_, valid, tables[a*q % p]))
                    if not any(valid):
                        break
                for t, word in enumerate(valid):
                    while word:
                        j = (word & -word).bit_length() - 1
                        word &= word - 1
                        states.append((q, sign, delta, j, t))
    return states


def lift(n, states, old, new, primes, square2, square3):
    tests = []
    for p in primes:
        x = pow(2, 1 << (n-1), p)
        tests.append((p, x, (x*x + 1) % p, {a*a % p for a in range(p)}))
    out = []
    for q, sign, delta, j0, t0 in states:
        for j in range(j0, new, old):
            if j >= 10 and q % 1024 not in square2:
                continue
            for t in range(t0, new//2, old//2):
                if t >= 4 and 2*q % 6561 not in square3:
                    continue
                for p, x, a, sq in tests:
                    if (q*a + sign*(x+delta)*pow(2, j, p)*pow(9, t, p)) % p not in sq:
                        break
                else:
                    out.append((q, sign, delta, j, t))
    return out


def controls():
    # Small primes outside the stated range admit short runs of the target form.
    for n in (3, 4):
        k = 1 << n
        m = k // 2
        x = 1 << m
        p = x*x + 1
        y = pow(3, (p-1)//(8*k), p)
        labels = {s*(1 << j)*(x+d) % p: (j, s, d)
                  for s in (-1, 1) for d in (-1, 1) for j in range(m)}
        check(len(labels) == 2*k)
        hits = 0
        for i in range(k):
            z = pow(2, i, p) * y % p
            j, s, d = labels[z*z % p]
            for t in range(3):
                r = z * 3**t % p
                r = min(r, p-r)
                q, rem = divmod(r*r - s*9**t*(1 << j)*(x+d), p)
                check(rem == 0 and q != 0)
                hits += (-BOUND <= q <= 2*BOUND)
        check(hits > 0)
        print("F", n, "small-quotient controls", hits)


def solve():
    levels = banks()
    lookups = {p: start_table(p) for p in levels[0]}
    square2 = {x*x % 1024 for x in range(1024)}
    square3 = {x*x % 6561 for x in range(6561)}
    for n in range(33, 45):
        states = candidates(n, lookups, square2, square3)
        counts = [len(states)]
        for old, new, primes in zip(PERIODS, PERIODS[1:], levels[1:]):
            states = lift(n, states, old, new, primes, square2, square3)
            counts.append(len(states))
            if new == 5040:
                # Independently recheck all second-stage survivors by Euler's criterion.
                for q, s, d, j, t in states:
                    for p in levels[0] + levels[1]:
                        x = pow(2, 1 << (n-1), p)
                        v = q*(x*x+1) + s*(x+d)*pow(2, j, p)*pow(9, t, p)
                        check(pow(v, (p-1)//2, p) != p-1, n, p, q, s, d, j, t)
                if n == 39:
                    print("survivors through 5040", states)
        check(counts == [*EXPECTED[n - 33], 0], n, counts)
        print(n, counts)


if __name__ == "__main__":
    controls()
    solve()
