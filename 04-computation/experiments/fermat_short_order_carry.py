"""Single normalized carry. Compare short-order reads to every sign pattern."""
from itertools import combinations
from math import gcd, isqrt, prod


def check(ok):
    if not ok:
        raise AssertionError("short-order carry check failed")


def read_strata(m, d, labels, fermat):
    # All computations in additive order d are on exact physical sites (m/d)*u.
    step = m // d
    units = {u for u in range(1, d) if gcd(u, d) == 1}
    half = set()
    for x in range(1, (d+1)//2):
        half.symmetric_difference_update((x*x % d,))
    half &= units
    squares = {x*x % d for x in units}
    while units:
        z = next(iter(units))
        orbit = {z*y % d for y in squares}
        units -= orbit
        keep = bool(orbit & half)
        check(not keep or orbit <= half)
        heights, reps = {}, []
        for u in orbit:
            if u in heights:
                continue
            reps.append(u)
            v, flip = u, 0
            while v not in heights:
                heights[v] = ((step*v-1).bit_count() & 1) if fermat else flip
                flip ^= 1
                v = 2*v % d
            check(v == u and flip == 0)
        check(all(heights[u] != heights[2*u % d] for u in orbit))
        bits = 0
        for i, g in enumerate(labels):
            x = g*g % d
            parity = sum(heights[u] ^ heights[x*u % d] for u in reps) % 2
            bits |= parity << i
        yield keep, bits, len(orbit)


def test(factors, fermat=False):
    m = prod(p**e for p, e in factors.items())
    if fermat:
        check(m in ((1 << k)+1 for k in (8, 16, 32, 64)))

    def sign(x):
        return sum(1 << i for i, p in enumerate(factors)
                   if pow(x, (p-1)//2, p) == p-1)

    representatives = {}
    x = 1
    while len(representatives) < 2**len(factors):
        if gcd(x, m) == 1:
            representatives.setdefault(sign(x), x)
        x += 1
    odd = sum(1 << i for i, e in enumerate(factors.values()) if e & 1)
    check((odd & sign(3)).bit_count() % 2 == 1)
    labels = [s * 3**((v & odd).bit_count() % 2)
              for v, s in representatives.items()]

    divisors = [1]
    for p, e in factors.items():
        divisors = [a*p**i for a in divisors for i in range(e+1)]
    outputs = [set() for _ in labels]
    costs, retained = {}, 0
    for d in sorted(divisors):
        if d == 1 or d > isqrt(m):
            continue
        for keep, bits, size in read_strata(m, d, labels, fermat):
            if bits:
                costs[bits] = min(costs.get(bits, size), size)
            if keep:
                retained += size
                for i, poly in enumerate(outputs):
                    if bits >> i & 1:
                        poly.symmetric_difference_update((d,))
    check(retained*retained < m)
    target, found = 0, set()
    for i, (v, s) in enumerate(representatives.items()):
        poly = outputs[i]
        expected = {p**j for p,e in factors.items()
                    if pow(labels[i],(p-1)//2,p) == p-1
                    for j in range(1, e+1) if p**j <= isqrt(m)}
        check(poly == expected)
        check(bool(poly) == (v not in (0, sign(3))))
        if poly:
            target |= 1 << i
            p = min(poly)
            check(p in factors)
            check(((m//p)**2 % m == 0) == (factors[p] > 1))
            found.add(p)

    # Exhaust the distinct response rows at their cheapest stratum cost.
    def covers(rows):
        union = 0
        for row in rows:
            union |= row
        return union == target

    best = min(sum(costs[b] for b in subset)
               for r in range(len(costs)+1)
               for subset in combinations(costs, r) if covers(subset))
    omit = max(p for p, e in factors.items() if e % 2)
    check(best == sum((p-1)//2 for p in factors if p != omit))
    check(4*best*best < m)
    if found and m < 2000000:
        row = bytearray(m)
        for x in range(1, m):
            if gcd(x, m) == 1:
                row[x*x % m] = row[3*x*x % m] = 1
        for p in found:
            step = m//p
            if factors[p] > 1:
                check(row == row[step:] + row[:step])
            else:
                check(all(sum(row[x::step]) % 2 == 0 for x in range(step)))
    print("modulus, retained, optimal, hits, labels",
          m, retained, best, target.bit_count(), len(labels))


if __name__ == "__main__":
    for factors in ({257:1}, {65537:1}, {641:1, 6700417:1}, {274177:1, 67280421310721:1}):
        test(factors, fermat=True)
    for factors in ({17:1, 97:1}, {17:2, 41:1}, {17:1, 41:1, 113:1},
                    {17:3, 97:1}, {17:2, 41:1, 97:1}):
        test(factors)
