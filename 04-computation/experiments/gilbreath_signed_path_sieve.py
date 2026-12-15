"""Checks for signed inverse paths and minimum integer sibling payments."""
from itertools import product
from math import comb, isqrt


def check(ok):
    if not ok:
        raise AssertionError("path check failed")


def path(turns):
    # 1 extends the interval to the left, 0 extends to the right.
    return [sum(turns[r:]) for r in range(len(turns) + 1)]


def chart(x, turns, signs):
    rows = [x]
    for sign in signs:
        y = rows[-1]
        rows.append([s * (b - a) for s, a, b in zip(sign, y, y[1:])])
    sites = path(turns)
    return [x[sites[0]]] + [rows[r][sites[r] + 1 - 2 * t] for r, t in enumerate(turns)]


def inverse(w, turns, signs):
    sites = path(turns)
    carried = [w[0]]
    for r, t in enumerate(turns):
        carried.append((1 - 2 * t) * signs[r][sites[r+1]] * (w[r+1] - carried[-1]))
    rows = [[carried[-1]]]
    for r in reversed(range(len(turns))):
        prev = rows[-1]
        y = [0] * (1 + len(prev))
        j = sites[r]
        y[j] = carried[r]
        for i in reversed(range(j)):
            y[i] = y[i+1] - signs[r][i] * prev[i]
        for i in range(j, len(prev)):
            y[i+1] = y[i] + signs[r][i] * prev[i]
        rows.append(y)
    return rows[::-1]


def signed_checks():
    tests = 0
    for d in range(1, 5):
        for t in product((0, 1), repeat=d):
            sites = path(t)
            for flat in product((-1, 1), repeat=d * (d+1) // 2):
                it = iter(flat)
                signs = [[next(it) for _ in range(k)] for k in reversed(range(1, d+1))]
                for a in range(d+1):
                    basis = [int(i == a) for i in range(d+1)]
                    rows = inverse(basis, t, signs)
                    check(chart(rows[0], t, signs) == basis)
                    for r, row in enumerate(rows):
                        for i, x in enumerate(row):
                            m = abs(i - sites[r])
                            check(abs(x) <= (d-r+1) * comb(m+d-r, m))
                tests += 1
    print("signed charts", tests)


def direct(x, j, d):
    ans = None
    for t in product((0, 1), repeat=d):
        y = x
        a = j
        total = 0
        for b in t:
            total += y[a + 1 - 2*b]
            a -= b
            y = [abs(u-v) for u, v in zip(y, y[1:])]
        ans = total if ans is None else min(ans, total)
    return ans


def payments(x, d):
    states = {d: 0}
    for _ in range(d):
        nxt = {}
        for j, cost in states.items():
            for b in (0, 1):
                price = cost + x[j + 1 - 2*b]
                nxt[j-b] = min(nxt.get(j-b, price), price)
        states = nxt
        x = [abs(u-v) for u, v in zip(x, x[1:])]
    return min(states.values())


def physical_checks():
    total = 0
    for d in range(1, 4):
        for x in product((1, 2, 3), repeat=2*d + 1):
            check(direct(x, d, d) == payments(x, d))
            total += 1
    # A constant positive row offers a zero-cost tail after the first payment.
    check(payments([1] * 17, 8) == 1)
    print("positive words", total)

    n = 210000
    s = bytearray(b"\1") * (n+1)
    for p in range(2, isqrt(n)+1):
        if s[p]:
            s[p*p::p] = b"\0" * ((n-p*p)//p+1)
    primes = [p for p in range(3, n+1) if s[p]]
    g = [(b-a)//2 for a,b in zip(primes, primes[1:])]
    packet = [i for i,p in enumerate(primes) if 100000 <= p <= 200000]
    lo, hi, bounds = [], [], []
    for d in range(1, 8):
        a = [payments(g[i-d:i+d+1], d) for i in packet]
        for j in range(0, len(packet), 128):
            i = packet[j]
            check(a[j] == direct(g[i-d:i+d+1], d, d))
        lo.append(min(a))
        hi.append(max(a))
        bounds.append(sum(v <= g[i]-2 for i,v in zip(packet, a)))
    print("prime origins", len(packet), "minima", lo, "maxima", hi, "affordable", bounds)


if __name__ == "__main__":
    signed_checks()
    physical_checks()
