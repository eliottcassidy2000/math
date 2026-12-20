"""Exact local carry-grid controls. No external packages needed."""
from itertools import product


def check(ok):
    if not ok:
        raise AssertionError("grid rigidity failed")


def separated():
    p = 65537
    orbits = set()
    for x, y in product(range(-15, 16), repeat=2):
        a = pow(9, x + 31*y, p)
        orbits.add(min(a*pow(2, i, p) % p for i in range(32)))
    check(len(orbits) == 31**2)
    print("F4 distinct difference orbits", len(orbits))


# Four sites, complementary 4-bit inputs share one truth-table cell.
A = list(product(range(2), repeat=2))


def cell(at):
    z = sum(at(x, y) << i for i, (x, y) in enumerate(A))
    return 1 << min(z, 15-z)


def parity(w):
    return w.bit_count() & 1


def controls():
    # Exact derivatives for all 3 by 3 difference neighborhoods.
    rows = set()
    for word in range(512):
        row = 0
        for a, b in A:
            for flip in (0, 1):
                def at(x, y):
                    i = 3*(x-a+1)+y-b+1
                    return ((word >> i) & 1) ^ (flip and i == 4)
                row ^= cell(at)
        rows.add(row)
    return rows


def predict(rule):
    # Boolean monomial coefficients by subset inversion.
    c = [parity(rule & (1 << min(x, 15-x))) for x in range(16)]
    for bit in (1, 2, 4, 8):
        for x in range(16):
            if x & bit:
                c[x] ^= c[x ^ bit]
    shapes = set()
    u = v = 0
    for x in range(1, 16):
        if c[x]:
            pts = [p for i, p in enumerate(A) if (x >> i) & 1]
            a, b = pts[0]
            shape = tuple((i-a, j-b) for i, j in pts)
            shapes ^= {shape}
            u ^= a
            v ^= b
    if shapes:
        return None
    return c[0], u, v


def tori(rules):
    count = 0
    # Quotient by (a,0),(shear,b) with twists e and f.
    for a, b in product(range(1, 4), repeat=2):
        reps = list(product(range(a), range(b)))
        for shear, e, f in product(range(a), range(2), range(2)):
            for h in range(1 << len(reps)):
                def lift(x, y):
                    j, r = divmod(y, b)
                    i, s = divmod(x-shear*j, a)
                    return ((h >> (s*b+r)) ^ i*e ^ j*f) & 1

                trace = d1 = d2 = 0
                for x, y in reps:
                    trace ^= cell(lambda i, j: lift(x+i, y+j))
                    d1 ^= lift(x, y) ^ lift(x+1, y)
                    d2 ^= lift(x, y) ^ lift(x, y+1)
                for rule, (c, u, v) in rules.items():
                    check(parity(trace & rule) == ((a*b*c ^ d1*u ^ d2*v) & 1))
                count += 1
    print("torus assignments with shear and twists", count)


if __name__ == "__main__":
    separated()
    codes = controls()
    stable = {}
    for i in range(256):
        ok = all(not parity(i & row) for row in codes)
        prediction = predict(i)
        check(ok == (prediction is not None))
        if ok:
            stable[i] = prediction
    print("2 by 2 stable rules, output types", len(stable), len(set(stable.values())))
    tori(stable)
