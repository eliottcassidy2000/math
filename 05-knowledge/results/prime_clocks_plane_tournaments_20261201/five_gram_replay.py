"""Exact certificate for five-parent square-clock covers with three heavy parents.

Run python3 -B five_gram_replay.py. All arithmetic deciding positive
definiteness is integer arithmetic. No floating-point or eigensolver is used.
"""
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt

SCALE = 10000


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def signed(x, p):
    r = x % p
    return min(r, p-r)


def projected_cap(cap):
    # Every qualifying g has at least one distinct rational overlap for each
    # prime denominator in (m/2,m], in addition to the numerator of the tick 1.
    limit = 2 * cap * (cap-1) + 1
    primes = [n for n in range(2, limit+1) if prime(n)]
    prefix = [0] * (limit+1)
    for q in primes:
        prefix[q] = 1
    for i in range(1, limit+1):
        prefix[i] += prefix[i-1]
    for p in reversed(primes):
        m = p // 2
        if 1 + prefix[m] - prefix[m//2] > cap:
            continue
        for g in range(2, m+1):
            count = 0
            for y in range(1, m+1):
                count += gcd(y, signed(g*y, p)) == 1
                if count > cap:
                    break
            if count <= cap:
                return p
    raise AssertionError("no eligible prime")


def first_joint_candidate(p, size, cap):
    m = p // 2
    # For q|y the y-th joint lattice vector fails primitivity via q precisely
    # when every other centered coordinate is also divisible by q.
    small_primes = [q for q in range(2, m+1) if prime(q)]
    divisible = {}
    for g in range(1, m+1):
        masks = {}
        for q in small_primes:
            mask = sum(1 << (y-1) for y in range(q, m+1, q) if signed(g*y, p) % q == 0)
            if mask:
                masks[q] = mask
        divisible[g] = masks

    def visible(masks):
        excluded = 0
        for mask in masks.values():
            excluded |= mask
        return m - excluded.bit_count()

    def extend(chosen, masks, options):
        if len(chosen) == size:
            return chosen, visible(masks)
        for index, g in enumerate(options):
            updated = {q: common for q, old in masks.items()
                       if (common := old & divisible[g].get(q, 0))}
            if visible(updated) <= cap:
                candidate = extend(chosen+(g,), updated, options[index+1:])
                if candidate is not None:
                    return candidate
        return None

    options = [g for g in range(2, m+1) if visible(divisible[g]) <= cap]
    return extend((1,), divisible[1], options)


def joint_cap(pair_limit, size, cap):
    for p in range(pair_limit, 4, -2):
        if prime(p):
            witness = first_joint_candidate(p, size, cap)
            if witness:
                return p, *witness
    raise AssertionError("no joint candidate")


def atan_bounds(x):
    partial = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(12))
    return partial, partial + x**25 / 25


def certify_pi():
    low5, high5 = atan_bounds(Fraction(1, 5))
    low239, high239 = atan_bounds(Fraction(1, 239))
    center = Fraction(314159265359, 10**11)
    assert center - Fraction(1, 10**10) < 16*low5 - 4*high239
    assert 16*high5 - 4*low239 < center + Fraction(1, 10**10)
    assert Fraction(22, 7)**17 / factorial(17) + Fraction(1, 10**10) < Fraction(1, 4*SCALE)
    return center


def roots(p, pi_center):
    output = []
    for t in range(p):
        x = (2 * (t if 2*t < p else t-p) * pi_center) / p
        cos = sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(9))
        sin = sum((-1)**j * x**(2*j+1) / factorial(2*j+1) for j in range(8))
        output.append((round(SCALE*cos), round(SCALE*sin)))
    return output


def prime_power_marks(m):
    # Each such q is forced in any prime cover of the upper half.
    forced = 0
    for q in range(2, m+1):
        if prime(q):
            power = q
            while power <= m//2:
                power *= q
            forced += power <= m
    return forced


def grams(p, angles):
    m = p // 2
    generator = next(g for g in range(2, p) if len({signed(pow(g, j, p), p) for j in range(m)}) == m)
    labels = [signed(pow(generator, j, p), p) for j in range(m)]
    quotient = [(pow(a, p-1, p*p)-1)//p for a in labels]
    columns = []
    for i in range(m):
        differences = [(quotient[(j+i) % m] - quotient[j]) % p for j in range(m)]
        column = []
        for t in range(1, m+1):
            entries = [angles[t*d % p] for d in differences]
            re, im = map(sum, zip(*entries))
            column.append((re, im, re*re+im*im))
        columns.append(column)
    return labels, columns


def certify_triples(p, pi_center):
    m = p // 2
    assert 1 + prime_power_marks(m) >= 8
    labels, columns = grams(p, roots(p, pi_center))
    triples = 0
    frequencies = 0
    for i, j in combinations(range(1, m), 2):
        exp = (0, i, j)
        normalized = min(tuple(sorted((v-base) % m for v in exp if v != base)) for base in exp)
        if (i,j) != normalized:
            continue
        triples += 1
        for t, (a,b,c) in enumerate(zip(columns[i], columns[j], columns[j-i]), 1):
            # Gram entries a_12=a, a_13=b, a_23=c; compare after subtracting
            # the desired spectral floor and an extra 6/SCALE for rounding.
            rare = p == 71 and labels[i] == 32 and labels[j] == 30
            floor_percent = (20 if t == 7 else 30) if rare else 25
            diag = m * (SCALE*(100-floor_percent)//100 - 6)
            total_sq = a[2] + b[2] + c[2]
            ac_re = a[0]*c[0] - a[1]*c[1]
            ac_im = a[0]*c[1] + a[1]*c[0]
            determinant = diag**3 - diag*total_sq + 2*(ac_re*b[0] + ac_im*b[1])
            assert diag > 0 and diag*diag > a[2] and determinant > 0, (p,i,j,t)
            frequencies += 1
    return triples, frequencies


def main():
    assert projected_cap(8) == 29
    limit = projected_cap(60)
    assert limit == 233
    pi_center = certify_pi()
    counts = [certify_triples(p, pi_center) for p in range(67, limit+1) if prime(p)]
    triples, frequencies = map(sum, zip(*counts))
    print(f"Pair-height caps 8 -> 29, 60 -> {limit}.")
    print(f"Certified {triples} normalized heavy triples at {len(counts)} primes, "
          f"using {frequencies} Hermitian determinants.")
    print("Exceptional spectral test only: p=71, heavy parents 1,32,30; "
          "characters +/-7 have floor 1/5 and the others floor 3/10.")
    larger_limit = projected_cap(120)
    assert larger_limit == 467
    for size, cap, pair_limit, expected in [(3, 60, limit, 173),
                                             (4, 120, larger_limit, 317),
                                             (5, 120, larger_limit, 293)]:
        p, parents, height = joint_cap(pair_limit, size, cap)
        assert p == expected
        print(f"joint cap: {size} parents, height <= {cap}, maximal prime {p}, "
              f"witness {parents}, height {height}")


if __name__ == "__main__":
    main()
