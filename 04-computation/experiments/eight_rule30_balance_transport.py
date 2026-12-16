"""Finite replay for the Rule 30 balance transport bound, Python 3.8+."""
from fractions import Fraction


def check(ok):
    if not ok:
        raise AssertionError()


def shield():
    masks = [0xffffffff, 0xf7d7f5d7, 0xe7d7e5d7, 0xe7d7e557,
             0xe6d7e457, 0xc6d7c457, 0xc6c7c447, 0x46474447,
             0x46464446, 0x44444444]
    states = set(range(32))
    for mask in masks:
        check(sum(1 << x for x in states) == mask)
        future = set()
        for x in states:
            for east in (0, 1):
                u = [1]+[(x >> j) & 1 for j in range(5)]+[east]
                future.add(sum((u[j] ^ (u[j+1] | u[j+2])) << j for j in range(5)))
        states = future
    check(all(x % 4 == 2 for x in states))


def audit(rows, m):
    # Rows store sites -3m-1 through 1 from low to high. The last row
    # supplies only the time-telescoping endpoint.
    N = len(rows)-1
    offset = 3*m+1
    bits = [[(v >> i) & 1 for v in rows] for i in range(offset+2)]
    changes = sum(x != y for x, y in zip(bits[offset], bits[offset][1:-1]))
    delta = []
    weights = []
    errors = []
    total = Fraction()
    power = Fraction(1)
    E = Fraction()
    for i in range(offset, 0, -1):
        west, site, east = bits[i-1:i+2]
        z = sum(not (x | y) for x, y in zip(site[:-1], east[:-1]))
        count = sum(west[:-1])
        spin = N-2*count
        gate = 2*z-N
        cross = sum(1-2*(x ^ (y | w))
                    for x, y, w in zip(west[:-1], site[:-1], east[:-1]))
        corr = Fraction(cross*N-spin*gate, N*N)
        rho = Fraction(gate, N)
        boundary = Fraction(2*(site[-1]-site[0]), N)
        check(Fraction(N-2*sum(site[:-1]), N) == rho*spin/N+corr+boundary)
        delta.append(min(z, N-z))
        weights.append(power)
        errors.append(corr)
        total += power*(corr+boundary)
        if abs(rho) == 1:
            check(corr == 0)
        else:
            E += corr*corr/(1-rho*rho)
        power *= rho
    center = Fraction(N-2*sum(bits[offset][:-1]), N)
    western = Fraction(N-2*sum(bits[0][:-1]), N)
    check(center == total+power*western)
    check(sum(w*c for w, c in zip(weights, errors))**2 <= (1-power**2)*E)
    for k in range(1, m+1):
        cost = sum(delta[3*k-2:3*k+1])
        check(changes <= 21*k*(cost+1))
    return changes, center, power, E


def rings():
    width, m = 12, 3
    mask = (1 << width)-1
    best = None
    for seed in range(mask+1):
        x = seed
        rows = [x]
        for _ in range(24):
            left = (x << 1 & mask) | (x >> (width-1))
            right = x >> 1 | ((x & 1) << (width-1))
            x = left ^ (x | right)
            rows.append(x)
        changes, center, power, E = audit(rows, m)
        if changes and center and rows[-1] == seed:
            best = (seed, changes, center)
        if seed in (0, 0x555, 0xaaa):
            check(changes == 0 and abs(center) == 1 and abs(power) == 1 and E == 0)
    check(best is not None)
    print("rings", mask+1, "cyclic active biased control", *best)


def seed_test(N=16384, m=12):
    rows = []
    offset = 3*m+1
    mask = (1 << (offset+2))-1
    x = 1
    cells = {0}
    for t in range(N+1):
        row = (x >> (t-offset) if t >= offset else x << (offset-t)) & mask
        rows.append(row)
        if t < 128:
            check(all(((row >> (offset+j)) & 1) == (j in cells)
                      for j in range(-offset, 2)))
            cells = {j for j in range(-t-1, t+2)
                     if (j-1 in cells) ^ ((j in cells) or (j+1 in cells))}
        x = (x << 2) ^ (x | (x << 1))
    changes, center, power, E = audit(rows, m)
    print("single seed, N, changes, spin sum", N, changes, int(N*center))
    print("product magnitude, covariance cost", float(abs(power)), float(E))


if __name__ == "__main__":
    shield()
    rings()
    seed_test()
