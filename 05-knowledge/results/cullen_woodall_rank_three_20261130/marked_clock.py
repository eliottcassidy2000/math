"""Enumerate marked prime cycles by literal walks, and verify ordinary H wrappers."""
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
CHECKERS = RESULTS / "chanpak_six_signed_height_pairs_20261118" / "rails.py"
# The spine is z,a,b,x,y,L_0,...,L_6,R_0,...,R_6.
Z, A, B, X, Y = range(5)
L, R = 5, 12
ORDER = 19


def tournament(positive):
    rows = [set() for _ in range(ORDER)]
    for i, j in combinations(range(ORDER), 2):
        forward = True
        if L <= i < j < R or R <= i < j:
            forward = (j - i) % 7 in (1, 2, 3)
        if i == Z and j >= R:
            forward = False
        if (i, j) == (X, Y):
            forward = positive
        tail, head = (i, j) if forward else (j, i)
        rows[tail].add(head)
    return rows


def enumeration(rows, n, phase):
    """Count by literal arc traversal, tracking whether the suffix is distinguished."""
    def walk(u, remaining, canonical, bonus, first_step):
        if not remaining:
            if not R <= u or Z not in rows[u]:
                return 0
            delta = (u - R - phase) % 7
            if delta not in (0, 1):
                return 0
            if bonus:
                return int(canonical)
            return int(delta != 0 or not canonical)
        total = 0
        for v in rows[u]:
            if v < L:
                continue
            if u < R <= v:
                total += walk(v, remaining-1, canonical and first_step, bonus, False)
            elif (u < R) == (v < R) and (v-u) % 7 in (1, 2):
                stays_canonical = canonical and u >= R and (v-u) % 7 == 1
                total += walk(v, remaining-1, stays_canonical, bonus, False)
        return total

    total = 0
    for g, h, bonus in [(A, B, False), (X, Y, True)]:
        if g in rows[Z] and h in rows[g] and L+phase in rows[h]:
            total += walk(L+phase, n, True, bonus, True)
    return total


def check_prime_cycles():
    neg, pos = tournament(False), tournament(True)
    assert sum(len(x ^ y) for x, y in zip(neg, pos)) == 2
    rot = list(range(L)) + [L+(i+1)%7 for i in range(7)] + [R+(i+1)%7 for i in range(7)]
    for board in (neg, pos):
        for i, j in combinations(range(ORDER), 2):
            assert (j in board[i]) != (i in board[j])
            assert (j in board[i]) == (rot[j] in board[rot[i]])
    for n in range(1, 9):
        counts = []
        for side, board in [(-1, neg), (1, pos)]:
            phases = [enumeration(board, n, t) for t in range(7)]
            assert phases == [n * 2**n + side] * 7
            counts.extend((phases[0], sum(phases)))
        print("n", n, "W,7W,C,7C", *counts)


# (core outgoing rows, mask of vertices beating terminal, slope, intercept).
NEG = {
    3: (((30,28,24,16,0), 3, 3, -1),
        ((222,204,248,176,226,195,8,64), 42, 672, -7)),
    5: (((30,28,24,16,0), 5, 5, -1),
        ((246,236,248,241,34,192,144,16), 68, 560, -7)),
    7: (((230,252,248,177,225,64,136,32), 6, 224, -1),
        ((62,44,24,48,34,4), 5, 49, -7)),
    13: (((22,28,24,1,8), 6, 26, -1),
         ((126,108,88,48,98,68,8), 17, 91, -7)),
}


def check_hamilton():
    import csv
    ops = run_path(str(CHECKERS))
    bank = RESULTS / "chanpak_birth_atlas_metagraph_20261117" / "metagraph" / "witnesses.tsv"
    with bank.open() as f:
        seeds = {int(r["count"]): tuple(map(int, r["outgoing_masks"].split(",")))
                 for r in csv.DictReader(f, delimiter="\t")}
    for d, pair in NEG.items():
        for scale, (rows, mask, slope, intercept) in zip((1, 7), pair):
            height, g, q = ops["reads"](rows, mask)
            assert (g, height+q-g) == (slope, intercept)
            shift = (slope // (d * scale)).bit_length()-1
            assert slope == (d*scale) << shift
            for width in (1, 2, 3):
                assert ops["count"](ops["wrap"](rows, mask, width)) == g*2**width+intercept
            for k in range(1, shift+1):
                target = scale * ((d << k)-1)
                assert ops["count"](seeds[target]) == target
            print("Hamilton negative ray", d, "scale", scale, "slope", slope,
                  "offset", intercept, "direct seeds through exponent", shift)
    flips = (
        (3, 3, 5, (218,252,185,176,224,65,140,32)),
        (4, 0, 2, (158,236,120,48,226,193,137,12)),
        (5, 6, 7, (446,380,376,208,224,456,385,262,24)),
        (6, 0, 2, (1008,861,985,465,736,974,640,258,592,136)),
    )
    for n, i, j, rows in flips:
        flipped = list(rows)
        flipped[i] ^= 1 << j
        flipped[j] ^= 1 << i
        expected = 7 * n * 2**n
        assert ops["count"](rows) == expected-7
        assert ops["count"](flipped) == expected+7
        print("upper single flip", n, expected-7, expected+7)
    for count in (23,25,161,175):
        assert ops["count"](seeds[count]) == count
        print("H", count, "rows", seeds[count])


def check_prime_cores():
    ops = run_path(str(CHECKERS))
    seen = set()
    for word in (HERE / "prime_cores.txt").read_text().splitlines():
        if word.startswith("#"):
            continue
        d, intercept, slope, mask, *rows = map(int, word.split())
        seen.add((d, intercept))
        height, g, q = ops["reads"](rows, mask)
        assert (g, height+q-g) == (slope, intercept)
        scaled = d * abs(intercept)
        shift = (slope//scaled).bit_length()-1
        assert (scaled << shift) == slope and d > shift
        for width in (1, 2):
            assert ops["count"](ops["wrap"](rows, mask, width)) == g*2**width+intercept
    odd_parts = [15,47,75,81,115,123,141,181,249]
    assert seen == {(d, b) for d in odd_parts for b in (-7,-1,1,7)}
    print("checked all four physical clocks on extra odd parts", odd_parts)


def power_in_quadratic_algebra(value, exponent, d, modulus):
    def multiply(a, b):
        x, y = a
        z, w = b
        return ((x*z+d*y*w) % modulus, (x*w+y*z) % modulus)
    result = (1, 0)
    while exponent:
        if exponent % 2:
            result = multiply(result, value)
        value = multiply(value, value)
        exponent //= 2
    return result


def check_primes():
    n = 141
    cullen = (n << n)+1
    assert pow(5, (cullen-1)//2, cullen) == cullen-1
    assert 2**n > isqrt(cullen)
    print("Cullen prime index", n, "decimal digits", len(str(cullen)))
    for n, d, a in [(3,-3,2),(6,-3,6),(30,-3,2),(75,-3,2),(81,-3,10),
                     (115,-1,11),(123,-3,6),(249,-3,4),(362,-1,2),(384,-3,6)]:
        woodall = (n << n)-1
        denominator = a*a-d
        assert gcd(2*d*denominator, woodall) == 1
        inverse = pow(denominator, -1, woodall)
        value = ((a*a+d)*inverse % woodall, 2*a*inverse % woodall)
        assert (value[0]**2-d*value[1]**2) % woodall == 1
        assert power_in_quadratic_algebra(value,(woodall+1)//2,d,woodall) == (woodall-1,0)
        two_part = (woodall+1) & -(woodall+1)
        assert two_part-1 > isqrt(woodall)
        print("Woodall prime index", n, "decimal digits", len(str(woodall)))


if __name__ == "__main__":
    check_prime_cycles()
    check_hamilton()
    check_prime_cores()
    check_primes()
