"""Checks for gilbreath-late-odd-payments.md. Pure Python."""

from collections import Counter
from itertools import product


def check(v):
    if not v:
        raise AssertionError("late payment check failed")


def wt(x):
    return bin(x).count("1")


def folds(w):
    return tuple(abs(a - b) for a, b in zip(w, w[1:]))


def strip_bits(f, v):
    n = len(f)
    D = 1 << (v.bit_length() - 1)
    h = v - D
    Q = 1 << (h - 1).bit_length()
    b = f
    for _ in range(h):
        b = folds(b)
    y = b
    for _ in range(D):
        y = folds(y)
    good = [i for i, bit in enumerate(y) if not bit and not any(b[i:i+D+1])]
    bad = [i for i, bit in enumerate(y) if not bit and any(b[i:i+D+1])]
    check(good[0] == 0)
    residues = {i % Q for i in bad}
    affected = {i for i in range(1, n)
                if any(((i - 1 - a) & (h - 1)) == h - 1 for a in residues)}
    # Check all the intermediate masks and the parity of every interval.
    for p, q in zip(good, good[1:] + [n]):
        for i in range(p + 1, q):
            if i not in affected:
                check(f[i] == int(((i - p - 1) & v) == v))
        if q < n:
            counts = Counter(i % D for i in range(p + 1, q) if y[i])
            check(all(count % 2 == 0 for count in counts.values()))
    m = n - 1
    J = 1 << wt(v)
    R = 1 << wt(h - 1)
    check(sum(f) * J * R <= m * R + len(residues) * ((m + Q - 1)//Q) * Q * J)
    return int(bool(bad)), int(bool(bad) and good[-1] > bad[0])


def binary_checks():
    # Every word with fixed anchor, both shorter tails and full periods.
    total = bad = reused = 0
    for v in range(3, 18):
        if v & (v - 1) == 0:
            continue
        for n in range(v + 1, 19):
            for tail in product((0, 1), repeat=n - v - 1):
                i, j = strip_bits((0,) * (v + 1) + tail, v)
                total += 1
                bad += i
                reused += j
    print("binary words, with charges, with later reset", total, bad, reused)


def actual_tie_checks():
    totals = Counter()
    # Every larger-parent route, splitting when tied at zero.
    for w in product(range(4), repeat=6):
        row = tuple((v, {False}) for v in w)
        while len(row) > 1:
            after = []
            for (a, ha), (b, hb) in zip(row, row[1:]):
                inherited = (ha if a > b else hb if a < b else ha | hb)
                charged = {flag or min(a, b) % 2 == 1 for flag in inherited}
                after.append((abs(a-b), charged))
            row = after
        v, possible = row[0]
        if v % 2 == 0:
            paid = any(x % 2 for x in w)
            check(possible == {paid})
            totals[bool(v), paid] += 1
    print("integer words by (positive apex, paid)", dict(totals))


def dyadic_checks():
    tested = free = 0
    for u in (2, 4, 8, 16):
        D = u // 2
        for n in range(u + 1, 18):
            for tail in product((0, 1), repeat=n - u - 1):
                f = (0,) * (u + 1) + tail
                b = tuple(x ^ z for x, z in zip(f, f[D:]))
                y = tuple(x ^ z for x, z in zip(f, f[u:]))
                tested += 1
                if any(not bit and any(b[i:i+D+1]) for i, bit in enumerate(y)):
                    continue
                free += 1
                points = [i for i, x in enumerate(folds(f)) if x]
                check(all(j - i >= u for i, j in zip(points, points[1:])))
        # Two impulses at the sharp spacing, with full supporting windows.
        row = tuple(int(x in (u, 2*u)) for x in range(3*u))
        count = 0
        for t in range(u):
            if t == D-1:
                b = row
            if t >= D:
                for at in (u, 2*u):
                    z = [i for i in range(at-t, at+1) if row[i] == 0]
                    check(len(z) == t + 1 - (1 << wt(t)))
                    check(all(any(b[i:i+t-D+2]) for i in z))
                    count += len(z)
            row = folds(row)
        check(count == 2 * ((3*u*u + 2*u)//8 - 2 * 3**(u.bit_length()-2)))
    print("dyadic words, free cases", tested, free)


def controls():
    # For dyadic v, true sign balance can coexist with every zero resetting.
    for v in (2, 4, 8, 16):
        f = (0,) * (v + 1) + (1,) * (v + 1)
        y = f
        for _ in range(v):
            y = folds(y)
        check(y == (0,) + (1,) * v + (0,))
        check(sum(f) * 2 == len(f))
        check(all(len(set(f[i:i + v + 1])) == 1 for i, x in enumerate(y) if not x))
    # A non-dyadic all-reset example attains the uncharged fraction.
    for v in range(3, 65):
        if v & (v - 1) == 0:
            continue
        P = 1 << v.bit_length()
        f = (0,) + tuple(int((j & v) == v) for j in range(P))
        check(strip_bits(f, v) == (0, 0))
        check(sum(f) * (1 << wt(v)) == P)


if __name__ == "__main__":
    controls()
    binary_checks()
    actual_tie_checks()
    dyadic_checks()
