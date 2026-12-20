"""Two conics for the quartic arrivals. Direct integer scans on small controls."""
from itertools import product
from math import gcd, isqrt, prod


def check(ok):
    if not ok:
        raise AssertionError("norm mask")


def scan(P, D):
    for u in range(1, P//2+1):
        v = isqrt(u*(P-u)//D)
        if D*v*v == u*(P-u):
            yield u, gcd(P, u)


def formulas(r, a, h):
    V = lambda j: (3**j-1)//2
    C = (3**r+3**(r-h))//4
    check(2*C-V(r)-V(a)-1 == 3**a*V(r-h-a))
    check(((C+7) % 9 == 8) == (r == 1))
    return V(r), V(a), C


def small(data):
    P = prod(p**e for p, e in data)
    U, W, C = formulas(len(data), sum(p % 3 == 1 for p, e in data),
                       sum(p % 3 == 2 and e % 2 for p, e in data))
    all_counts = []
    for D, s, target in [(1, 1, U), (3, 27, W)]:
        all_chords = list(scan(P, D))
        kept = [(u, g) for u, g in all_chords if gcd(g, P//g) == 1]
        check(len(kept) == target)
        z = {g: sum(t*t % g == 0 for t in range(g)) for u, g in kept}
        weighted = sum(z[g] for u, g in kept)
        starts = sum(0 != y*y % P and y*y*(y*y-s) % P == 0
                     for y in range(1, P//2+1))
        check(weighted == starts)
        all_counts.append(len(all_chords))
        if D == 1:
            check(sum(u % 3 == 1 for u, g in kept) == C)
            full = sum(u % 3 == 1 for u, g in all_chords)
            check(sum(pow(g, 3, 9) for u, g in kept if u % 3 == 1) % 9 == C % 9)
    check(2*full == 1+sum(all_counts))
    return P, U, W, C, full


def main():
    pool = (5, 13, 17, 29, 37, 41)
    rows = []
    for powers in product(range(5), repeat=len(pool)):
        data = [(p, e) for p, e in zip(pool, powers) if e]
        P = prod(p**e for p, e in data)
        if P <= 100_000 and P % 3 == 2:
            rows.append(small(data))
    print("direct scans", len(rows))
    print("P,U1,U3,C,C_all", next(row for row in rows if row[0] == 5**3*13**2))
    for n in range(3, 5):
        print("F", n, small([(2**(2**n)+1, 1)]))
    tests = 0
    for r in range(1, 65):
        for a in range(r):
            for h in range(1, r-a+1, 2):
                U, W, C = formulas(r, a, h)
                B = 1+r.bit_length()
                mod = 1 << (B+1)
                phase = (4*(C % (1 << (B-1)))-3**r) % mod
                check([j for j in range(r+1) if pow(3, j, mod) == phase] == [r-h])
                tests += 1
    print("sign populations", tests)


if __name__ == "__main__":
    main()
