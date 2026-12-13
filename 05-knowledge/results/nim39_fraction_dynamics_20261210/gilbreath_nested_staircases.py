"""Exact Young covers for the photographed rectangle, and Odlyzko table interpolation."""
from fractions import Fraction
from itertools import product
from math import isqrt

from gilbreath_photo_decoder import read_palette

# Table 2 in Odlyzko, printed page 9. Index j stands for x=10**j.
TABLE = {
    2: (25, 5), 3: (168, 15), 4: (1229, 35), 5: (9592, 65),
    6: (78498, 95), 7: (664579, 135), 8: (5761455, 175),
    9: (50847534, 248), 10: (455052511, 329), 11: (4118054813, 417),
    12: (37607912018, 481), 13: (346065536839, 635),
}


def odd_primes(limit):
    sieve = bytearray([1])*(limit+1)
    for k in range(2, isqrt(limit)+1):
        if sieve[k]:
            sieve[k*k::k] = bytes((limit-k*k)//k+1)
    return [p for p in range(3, limit+1) if sieve[p]]


def triangle(gaps):
    row = list(gaps)
    while row:
        yield row
        if max(row) <= 1:
            break
        row = [abs(a-b) for a,b in zip(row, row[1:])]


def maximal_intervals(orange):
    end = 0
    maximal = []
    for left, right in sorted(orange, key=lambda pair: (pair[0], -pair[1])):
        if right > end:
            maximal.append((left, right))
            end = right
    return maximal


def area(left, right):
    width = right-left
    return width*(width+1)//2


def best_cover(targets, allow, cost=area):
    # Prefix cost, piece count, previous cut. A prefix with no cover fails explicitly.
    best = [(0, 0, None)]
    for stop, (_, right) in enumerate(targets, 1):
        best.append(min((best[start][0]+cost(left, right), best[start][1]+1, start)
                        for start, (left, _) in enumerate(targets[:stop])
                        if allow(left, right)))
    weights = [new[0]-old[0] for old, new in zip(best, best[1:])]
    assert all(w >= 0 for w in weights)
    for start, (left, _) in enumerate(targets):
        subtotal = 0
        for k, (_, right) in enumerate(targets[start:], start):
            subtotal += weights[k]
            if allow(left, right):
                assert subtotal <= cost(left, right)
    pieces = []
    stop = len(targets)
    while stop:
        start = best[stop][2]
        pieces.append((targets[start][0], targets[stop-1][1]))
        stop = start
    assert sum(cost(*p) for p in pieces) == sum(weights)
    return pieces[::-1], weights


def footprint(pieces):
    return {(i, j) for left, right in pieces
            for i in range(left, right) for j in range(i+1, right+1)}


def unit_slope(i, j):
    return j <= 2*i


def sharp_slope(i, j):
    return i >= 1 and 3*(j-i-1) <= i


def photo():
    rows = read_palette(None)
    orange = {(i, i+t+1) for t,row in enumerate(rows) for i,c in enumerate(row) if c == "+"}
    assert len(orange) == 505
    targets = maximal_intervals(orange)
    hull = footprint(targets)
    assert orange <= hull and all(sharp_slope(*p) for p in hull)
    return orange, targets, hull


def log_lower(n):
    # ln(n)=k ln(2)+ln(n/2^k), using 12 positive terms of 2 atanh.
    def series(z):
        return 2*sum(z**j / j for j in range(1, 24, 2))
    k = n.bit_length()-1
    return k*series(Fraction(1, 3)) + series(Fraction(n-2**k, n+2**k))


def table_consequences():
    primes = odd_primes(1000)
    gaps = [(b-a)//2 for a,b in zip(primes, primes[1:])]
    contacts = []
    logs = [log_lower(p) for p in primes]
    for t,row in enumerate(triangle(gaps)):
        for x,h in enumerate(row):
            if h >= 2:
                assert x > 0 and x >= 3*t and t < logs[x]**2
                assert 7*(x-2) >= 19*t
                if x == 3*t:
                    contacts.append((x,t))
    assert contacts == [(21,7),(24,8)]
    assert len(gaps)-1 == TABLE[3][0]-3
    for j in range(4,14):
        t_max = TABLE[j][1]-2
        x_min = TABLE[j-1][0] - 2 - t_max
        assert x_min > 3*t_max and 7*(x_min-2) > 19*t_max
        assert log_lower(3*x_min+1)**2 > t_max
    print("Table 2 implication through right index", TABLE[13][0]-3, "contacts", contacts)


def check_cover():
    orange, targets, hull = photo()
    print("Photo orange, maximal generators, union area, total generator cost:",
          len(orange), len(targets), len(hull), sum(area(*p) for p in targets))
    assert (len(targets), len(hull), sum(area(*p) for p in targets)) == (65, 946, 1856)
    def one_piece(i, j):
        return 1

    for allow, optimum in ((unit_slope, ((1198,35), (8,8))), (sharp_slope, ((1273,38), (18,18)))):
        for price, expected in zip((area, one_piece), optimum):
            pieces, dual = best_cover(targets, allow, price)
            assert orange <= footprint(pieces)
            assert (sum(dual), len(pieces)) == expected
            print(allow.__name__, price.__name__, "price", sum(dual), "pieces", len(pieces),
                  "area with multiplicities", sum(area(*p) for p in pieces))
            if price is not area:
                print("minimum cardinality:", pieces)
    # Exhaust all subfamilies of the possible pieces on a tiny unit-slope triangle.
    candidates = [(i,j) for i in range(5) for j in range(i+1,6) if unit_slope(i,j)]
    options = []
    for mask in product((False, True), repeat=len(candidates)):
        pieces = [p for bit,p in zip(mask,candidates) if bit]
        options.append((sum(area(*p) for p in pieces), footprint(pieces)))
    for _, required in options:
        _, dual = best_cover(maximal_intervals(required), unit_slope)
        assert sum(dual) == min(cost for cost, cover in options if required <= cover)


def recover_bits(rows):
    # Read one binary cell per support endpoint. The rightmost coefficient is one.
    bits = []
    for k in range(len(rows)+len(rows[0])-1):
        t = min(k, max(14, k-len(rows[0])+1))
        bit = int(rows[t][k-t])
        for j in range(t):
            if j & ~t == 0:
                bit ^= bits[k-t+j]
        bits.append(bit)
    return bits


def halved_seed(word):
    modulus = 1 << len(word)
    inv3 = pow(3, -1, modulus)
    seed = 0
    for bit in reversed(word):
        seed = ((2*seed-1)*inv3 if bit else 2*seed) % modulus
    state = seed
    for bit in word:
        assert state % 2 == bit
        state = (3*state+1)//2 if bit else state//2
    return seed


def photographic_codes():
    rows = read_palette(None)
    assert all(c != "+" for row in rows[14:] for c in row)
    bits = recover_bits(rows)
    n = len(bits)
    assert n == 208
    primes = odd_primes(2000)
    gaps = [(b-a)//2 for a,b in zip(primes, primes[1:])][:n]
    assert primes[n] == 1291 and bits == [v % 2 for v in gaps]
    columns = {"wall": lambda k: 0, "unit": lambda k: k//2,
               "triple": lambda k: max(0, (3*k-1)//4), "top": lambda k: k}
    codes = {}
    for name, index in columns.items():
        word = []
        for k in range(n):
            t = k-index(k)
            word.append(sum(bits[k-j] for j in range(t+1) if j & ~t == 0) % 2)
        codes[name] = f"{halved_seed(word):052x}"
    print("Photo-derived Collatz codes modulo 2^208", codes)
    row = gaps
    edge = []
    while row:
        edge.append(row[-1])
        row = [abs(a-b) for a,b in zip(row,row[1:])]
    capacities = []
    for name in ("triple","unit","wall"):
        depth = n-columns[name](n)
        cap = 1
        for value in reversed(edge[:depth]):
            assert value <= cap
            cap += value
        capacities.append(cap)
    assert capacities == [35,55,108]
    for extra, expected in [(1297, 3), (1373, 2), (1409, 1), (1549, 0)]:
        assert extra in primes and extra % 4 == primes[n+1] % 4
        added = (extra-primes[n])//2
        assert sum(added <= cap for cap in capacities) == expected
        # Independent literal computation on all sites in the extended cone.
        orange = [(i,i+t+1) for t,row in enumerate(triangle(gaps+[added]))
                  for i,value in enumerate(row) if value >= 2]
        safe = [all(f(*pair) for pair in orange) for f in
                (sharp_slope, unit_slope, lambda i,j: i > 0)]
        assert safe == [added <= cap for cap in capacities]
        print("Appended prime", extra, "triple, unit, wall", safe)


if __name__ == "__main__":
    table_consequences()
    check_cover()
    photographic_codes()
