"""Exact E61 search over both receivers with <=8 core vertices and unlimited singleton SCCs."""
from functools import cache
from math import gcd
from pathlib import Path
import json
import csv


ATLAS_DIR = Path(__file__).resolve().parents[1] / "merged_metagraph_black_quotient_bridges_20261020"
TARGET = 2**60 * (2**61 - 1)


def representatives(n):
    if n <= 7:
        atlas = json.loads((ATLAS_DIR / f"census_n{n}.json").read_text())
        for row in atlas["classes"]:
            mask = row["representative"]
            edges = {(x, y) for x in range(n) for y in range(x)}
            for j, (x, y) in enumerate(atlas["tiles"]):
                if mask & (1 << j):
                    edges.remove((x - 1, y - 1))
                    edges.add((y - 1, x - 1))
            yield edges, 1, row["H"], 1
        return

    ledger = ATLAS_DIR.parent / "session67_metagraph_enumeration_information_20261026/session67-root/output/nodes_8.tsv"
    tiles = [(i, j) for i in range(n) for j in range(i + 2, n)]
    with ledger.open() as handle:
        for row in csv.DictReader(handle, delimiter=chr(9)):
            mask = int(row["ordinary_representative"])
            if mask != int(row["merged_representative"]):
                continue
            edges = {(i, i + 1) for i in range(n - 1)}
            for k, (i, j) in enumerate(tiles):
                edges.add((i, j) if mask & (1 << k) else (j, i))
            multiplicity = 1 if row["self_converse"] == "1" else 2
            yield edges, multiplicity, None, int(row["tilings_tc"])


def slot_profiles():
    # Every nonempty transitive receiver is a singleton padded by additional singletons.
    profiles = {(1, 2, 3)}
    core_count = 0
    for n in range(3, 9):
        for edges, multiplicity, known_height, board_mass in representatives(n):
            if any(not any((i, j) in edges and (j, k) in edges and (k, i) in edges
                           for j in range(n) for k in range(n)) for i in range(n)):
                continue
            core_count += multiplicity
            preds = [sum(1 << i for i in range(n) if (i, j) in edges) for j in range(n)]

            @cache
            def ends(subset, last):
                rest = subset ^ (1 << last)
                if not rest:
                    return 1
                return sum(ends(rest, i) for i in range(n) if rest & preds[last] & (1 << i))

            heights = [1] + [sum(ends(z, i) for i in range(n) if z & (1 << i)) for z in range(1, 1 << n)]
            full = (1 << n) - 1
            two = []
            for z in range(full + 1):
                value = 0
                t = z
                while True:
                    value += heights[t] * heights[z ^ t]
                    if not t:
                        break
                    t = (t - 1) & z
                two.append(value)
            three = sum(two[z] * heights[full ^ z] for z in range(full + 1))
            assert known_height is None or heights[full] == known_height
            assert heights[full] % board_mass == 0
            profiles.add((heights[full], two[full], three))
    return core_count, sorted(profiles)


def valuation(n):
    return (abs(n) & -abs(n)).bit_length() - 1


def padding_pairs(left, right, difference):
    """All i,j>=0 with left*2^i-right*2^j=difference, for nonzero difference."""
    k = valuation(difference)
    lval, rval = valuation(left), valuation(right)
    lodd, rodd = left >> lval, right >> rval
    candidates = set()
    # The smaller of the two valuations equals k if they are unequal.
    for left_term in (True, False):
        low, other = (lval, right) if left_term else (rval, left)
        if k < low:
            continue
        pad = k - low
        value = (left << pad) - difference if left_term else (right << pad) + difference
        if value <= 0 or value % other:
            continue
        ratio = value // other
        if ratio & (ratio - 1):
            continue
        iother = ratio.bit_length() - 1
        candidates.add((pad, iother) if left_term else (iother, pad))
    # Equal valuations reduce to a fixed odd-part difference.
    odd_gap = lodd - rodd
    if odd_gap and difference % odd_gap == 0:
        ratio = difference // odd_gap
        if ratio > 0 and not (ratio & (ratio - 1)):
            common = ratio.bit_length() - 1
            if common >= max(lval, rval):
                candidates.add((common - lval, common - rval))
    return candidates


def transitive_lower_bound(a, b):
    s, t, u, v = 2**a, 2**b, 3**a, 3**b
    return 3 - 2*t - 4*s + 7*s*t - 2*s*v - 2*u*t + 2*u*v


def check_order_boundary():
    assert 2 * 3**77 > 3 * (TARGET + 1)
    pairs = [(a, 76-a) for a in range(2, 75) if transitive_lower_bound(a, 76-a) <= TARGET + 1]
    assert pairs == [(2, 74), (3, 73), (73, 3), (74, 2)]
    for a, b in pairs:
        base = transitive_lower_bound(a, b)
        triangle_term = transitive_lower_bound(a-2, b) if a > b else transitive_lower_bound(a, b-2)
        assert base + 4 * triangle_term > TARGET + 1
    print("maximum total receiver order at E61:", 75)


def main():
    check_order_boundary()
    class_count, profiles = slot_profiles()
    accepted = set()
    count = 0
    for a, s, u in profiles:
        for b, t, v in profiles:
            if a == b == 1 or gcd(a, b) != 1:
                continue
            for e in (-1, 1):
                for i, j in padding_pairs(s*b, t*a, 2*(e-a*b)):
                    x, y = s << i, t << j
                    c, d = u*3**i, v*3**j
                    assert x*b - a*y + 2*a*b == 2*e
                    h13 = 3*a*b-2*a*y-4*x*b+7*x*y-2*x*d-2*c*y+2*c*d
                    accepted.add(h13 + e)
                    count += 1
    print("ordinary singleton-free cores through 8:", class_count)
    print("distinct (H,S,S3) profiles including singleton:", len(profiles))
    print("solutions by ordered profile pair, sign and padding:", count)
    print("distinct midpoints outside transitive/transitive family:", len(accepted))
    if accepted:
        print("maximum midpoint in this finite part:", max(accepted))
    print("E61 in finite part:", TARGET in accepted)


if __name__ == "__main__":
    main()
