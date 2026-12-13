"""Exact witnesses for the Newton seed, the prime cones and the wheel-safe boundary machine."""
from itertools import accumulate, combinations, product
from math import comb, gcd, isqrt


def differences(row):
    return [abs(b-a) for a,b in zip(row,row[1:])]


def primes_upto(limit):
    return [n for n in range(2,limit+1) if all(n % k for k in range(2,isqrt(n)+1))]


def shape_distance_readout():
    def mixed_weight(left, right, i, j):
        a, b = left[i-1:i+1]
        c, d = right[j-1:j+1]
        return abs(a-d) + abs(b-c) - abs(a-c) - abs(b-d)

    sizes = range(35)
    simplex = [[comb(n+d-1, d) if n else 0 for n in sizes] for d in range(1, 6)]
    polygonal = [[n + (s-2)*n*(n-1)//2 for n in sizes] for s in range(3, 10)]
    assert simplex[1] == polygonal[0]
    for left, right in product(simplex, polygonal):
        for i, j in product(range(1, len(left)), range(1, len(right))):
            common = max(0, min(left[i], right[j]) - max(left[i-1], right[j-1]))
            assert mixed_weight(left, right, i, j) == 2*common

    for site in (0, 1, 13):
        full = [1 for _ in sizes]
        punctured = [int(i != site) for i in sizes]
        for depth in range(1, 7):
            full = list(accumulate(full))
            punctured = list(accumulate(punctured))
            if depth >= 2:
                for i in range(1, len(full)):
                    lost = comb(i-site+depth-2, depth-2) if i >= site else 0
                    delta = mixed_weight(full, full, i, i) - mixed_weight(punctured, punctured, i, i)
                    assert delta == 2*lost
    print("Mixed differences recover interval overlaps and every tested punctured simplex layer.")


def binary_tapes():
    for h in (1, 2, 5):
        for word in product((0,1),repeat=8):
            bits = (0,0)+word
            row = [1]+[2+2*h*b for b in bits[1:]]
            for t in range(len(bits)):
                read = sum(bits[j] for j in range(t+1) if j & ~t == 0) % 2
                assert row[0] == 1+(2*h-2)*read
                row = differences(row)
    possible = [(1,1)]
    accepted = {3,5}
    for n in range(2,6):
        new = []
        for coeffs in possible:
            for b in (0,1):
                c = coeffs+(b,)
                entry = 1+2*sum(v*comb(n,j) for j,v in enumerate(c))
                if entry in primes_upto(entry):
                    accepted.add(entry)
                    new.append(c)
        possible = new
    assert not possible and accepted == {3,5,7,11,19}
    print("Binary tape realizations and monotone prime obstruction passed.")


def wheel_continuation():
    # Real primes through 1303, followed by h(h+1)+1301, then a constant gap.
    primes = primes_upto(1303)
    assert len(primes) == 213 and primes[-2:] == [1301,1303]
    base = [b-a for a,b in zip(primes,primes[1:])] + [2*h for h in range(2,106)]
    assert len(base) == 316
    assert all(gcd(h*(h+1)+1301,105)==1 for h in range(105))
    row = base + [210]*55
    t = 0
    while any(v not in (0,2) for v in row[1:]):
        assert row[0] == 1
        row = differences(row)
        t += 1
    radius = max(j for j,v in enumerate(row) if j and v)
    assert (t,radius,row[0]) == (27,314,1) and row[-1] == 0
    bits = [v//2 for v in row[:radius+1]]
    s = 628
    hits = []
    for j in range(1,radius+1):
        age = s-t-1-j
        hits.append(sum(bits[k] for k in range(j,radius+1) if (k-j) & ~age == 0) % 2)
    assert sum(hits) == 84
    for s in (628,1140):
        row = base+[210]*(s+1-len(base))
        row[s] = 420
        for _ in range(s):
            assert row[0] == 1
            row = differences(row)
        assert row[0] == 41
    print("Wheel 105: binary at 27, support through 314, 84 contacts, leading 41.")


def prime_chambers():
    # Tests the deterministic part for every subtuple of this small artificial host.
    length, levels, ratio, base, scale = 8, 3, 5, 256, 210
    for exps in combinations(range(11),length):
        raw = [scale*base**i for i in exps]
        gaps = differences(raw)
        for t in range(levels+1):
            assert all(y>ratio*x for x,y in zip(gaps,gaps[1:]))
            for j,v in enumerate(gaps):
                modulus = scale*base**exps[j+1]
                assert (v-(-1)**(t+1)*scale*base**exps[j]) % modulus == 0
            gaps = differences(gaps)
    print("Lacunary host lemma checked on all 165 subtuples.")


if __name__ == "__main__":
    shape_distance_readout()
    binary_tapes()
    wheel_continuation()
    prime_chambers()
