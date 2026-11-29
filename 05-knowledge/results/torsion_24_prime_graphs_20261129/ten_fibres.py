"""Project all five-site tilings and count two-block path-cover coefficients."""
from collections import Counter, defaultdict
from itertools import permutations, product
import json
from pathlib import Path

ATLAS = Path(__file__).resolve().parents[1] / "merged_metagraph_black_quotient_bridges_20261020/census_n5.json"
TILES = [(5, 1), (4, 1), (3, 1), (5, 2), (4, 2), (5, 3)]


def wins(mask, a, b):
    tile = (max(a, b), min(a, b))
    backward = tile in TILES and bool(mask & (1 << TILES.index(tile)))
    return (a > b) != backward


def path_cover_coefficients(mask):
    """Collapse runs from sites 1 and 5 in paths of the substituted tournament."""
    edge = (1, 5) if wins(mask, 1, 5) else (5, 1)
    coefficients = Counter()
    for singles in permutations((2, 3, 4)):
        for gaps in product(((), (1,), (5,), edge), repeat=4):
            word = gaps[0]
            for single, gap in zip(singles, gaps[1:]):
                word += (single,) + gap
            if 1 in word and 5 in word and all(wins(mask, a, b) for a, b in zip(word, word[1:])):
                coefficients[word.count(1), word.count(5)] += 1
    return coefficients


def check_modular_rules():
    lower_residues = set()
    for sign in (-1, 1):
        for odd_height in range(1, 18, 2):
            lower_residues.add((9 * odd_height - 9 * sign) % 9)
            lower_residues.add((9 * odd_height + 7 * sign) % 9)
    assert lower_residues == {0, 2, 7}
    assert all((2 ** (p - 1) * (2 ** p - 1)) % 9 == 1 for p in (3, 5, 7, 61))

    allowed = set()
    for alpha, beta, sign in product((-1, 1), repeat=3):
        for ab in range(3):
            gain = (2 + alpha - beta) * ab
            center = (alpha * beta - 1) * ab - sign
            if (gain - 2 * sign) % 3 == 0 and center % 3 == 1:
                allowed.add((sign, alpha, beta, ab))
    assert allowed == {(1, 1, -1, 2), (-1, 1, 1, 2), (-1, -1, -1, 2)}

    for a, b, u, v in product(range(1, 8, 2), repeat=4):
        for s, t in product((0, 4), repeat=2):
            gain = s * b - a * t + 2 * a * b
            lower_height = 3*a*b - 2*a*t - 4*s*b + 7*s*t - 2*s*v - 2*u*t + 2*u*v
            for sign in (-1, 1):
                if (gain - 2*sign) % 8 == 0 and (lower_height + sign) % 4 == 0:
                    assert {s, t} == {0, 4}
    print("lower midpoint residues mod 9:", sorted(lower_residues))
    print("upper (sign, parity signs, height product) mod 3:", sorted(allowed))


def main():
    atlas = json.loads(ATLAS.read_text())
    assert atlas["tiles"] == [list(tile) for tile in TILES]
    heights = [atlas["classes"][node["classes"][0]]["H"] for node in atlas["nodes"]]
    rows = defaultdict(list)
    for mask, owner in enumerate(atlas["pi"]):
        x, q, u, r, y, v = ((mask >> j) & 1 for j in range(6))
        divisor = (u + v, q, r)
        rows[divisor].append((heights[owner], owner))
        if u + v == q + r == 1:
            aligned = int(u == q)
            predicted = ((1 if y != aligned else 5) if x == aligned else
                         (2 if aligned else (9 if y else 6)))
            assert owner == predicted

    print("divisor exponents | heights | number of owners")
    for d, entries in sorted(rows.items()):
        if d not in ((0, 0, 0), (2, 1, 1)):
            print(d, sorted({h for h, _ in entries}), len({o for _, o in entries}))

    coefficients = [path_cover_coefficients(mask) for mask in (12, 28, 13, 29)]
    pairs = sorted(set.union(*(set(c) for c in coefficients)))
    print("(A runs, B runs) | counts for masks 12,28,13,29")
    for pair in pairs:
        print(pair, *(c[pair] for c in coefficients))
    for left, right, extra in ((0, 1, 0), (2, 3, 2)):
        gain = {(1, 1): extra, (2, 1): 1, (1, 2): -1}
        assert all(coefficients[right][p] - coefficients[left][p] == gain.get(p, 0) for p in pairs)

    check_modular_rules()


if __name__ == "__main__":
    main()
