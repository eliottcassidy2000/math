"""Exact finite tests for research/torus-fano-children.md, Python 3.10+."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

from torus_return_heights import loop, check

LETTERS = {"A": "jMK", "B": "PKPKKMK", "J": "VPPKMMMK"}
WORDS = sorted(set(map("".join, permutations("ABBJJ"))))


def adjacent(v, w, pair):
    return any(v[i:i+2] in (pair, pair[::-1]) and
               v[:i]+v[i+1]+v[i]+v[i+2:] == w for i in range(4))


def main():
    maps = {w: loop("".join(LETTERS[c] for c in w)) for w in WORDS}
    Q = maps[WORDS[0]][2]
    check(Q == 25366448111847648 and Q % 49 == 1 and Q % 9 == 6)
    check(len(maps) == 30 and all(s == 1 and m == Q and b % 14 == 0
                                  for s, b, m in maps.values()))
    a = {w: b//14 for w, (_, b, _) in maps.items()}
    check(len(set(a.values())) == 30 and all(0 < 7*v < Q for v in a.values()))
    check(loop(LETTERS["A"]+LETTERS["B"])[1]-loop(LETTERS["B"]+LETTERS["A"])[1] == 42)
    for t in range(3):
        ys = [v for v in a.values() if v % 3 == t]
        check(len(ys) == 10 and {v % 8 for v in ys} == set(range(7)))
    print("mod 16 addresses", [(b, [w for w in WORDS if a[w] % 16 == b]) for b in (8, 9)])
    F = {0, 1, 3}
    check(sorted((i-j) % 7 for i, j in permutations(F, 2)) == list(range(1, 7)))
    lines = []
    for i, j in combinations(range(5), 2):
        residues = {a[w] % 7 for w in WORDS if w[i] == w[j] == "B"}
        for sign, b in product((1, -1), range(7)):
            if residues == {(b + sign*s) % 7 for s in F}:
                lines.append((i, j, sign, b))
    check(lines == [(0, 2, -1, 2), (1, 4, 1, 3)])
    print("B positions, sign, translation", lines)

    # Three independent directed transpositions. A single changed bit must
    # preserve all three ternary digits, even when the other two bits are off.
    pairs = []
    for i in range(3):
        pairs.append([(v, w, (a[w]-a[v]) % 7) for v, w in permutations(WORDS, 2)
                      if sum(x != y for x, y in zip(v, w)) == 2
                      and (a[w]-a[v]) % 3**(3-i) == 0
                      and (a[w]-a[v]) % 7 in (1, 2, 4)])
    cubes = Counter()
    special = Counter()
    local = set()
    ordered = set()
    for tri in product(*pairs):
        if {h for _, _, h in tri} != {1, 2, 4}:
            continue
        offsets = [Q**i * (a[w]-a[v]) for i, (v, w, _) in enumerate(tri)]
        if sum(offsets) % 49 == 0:
            continue
        base = sum(Q**i * a[v] for i, (v, _, _) in enumerate(tri))
        corners = [base + sum(z*b for z, b in zip(offsets, bits))
                   for bits in product((0, 1), repeat=3)]
        check(len(set(corners)) == 8 and len({x % 27 for x in corners}) == 1)
        check(Counter(x % 7 for x in corners) == Counter([*range(7), base % 7]))
        check(len({x % 49 for x in corners}) == 8)
        key = base % 27, base % 7
        cubes[key] += 1
        v, w, _ = tri[-1]
        if adjacent(v, w, "AB"):
            special[key] += 1
            if all(adjacent(x, y, "BJ") for x, y, _ in tri[:2]):
                local.add(key)
                if tuple(h for _, _, h in tri) == (1, 2, 4):
                    ordered.add(key)
    check((len(cubes), sum(cubes.values()), min(cubes.values())) == (189, 5857, 1))
    check(len(special) == 172 and len({t for t, _ in special}) == 27)
    print("transposition cubes, covered pairs", sum(cubes.values()), len(cubes))
    print("last AB swap, covered pairs", sum(special.values()), len(special))

    def prepend(classes, length):
        return Counter(((z+Q*t) % 3**length, (z+r) % 7)
                       for z in a.values() for t, r in classes)

    local4 = prepend(local, 4)
    ordered4 = prepend(ordered, 4)
    ordered5 = prepend(ordered4, 5)
    check((len(local), len(local4)) == (113, 567))
    check((len(ordered), len(ordered4), len(ordered5)) == (66, 556, 1701))
    check(min(ordered5.values()) == 8)
    print("BJ, BJ, AB adjacent pairs at depths 3,4", len(local), len(local4))
    print("ordered 1,2,4 additionally at depths 3,4,5",
          len(ordered), len(ordered4), len(ordered5))

    fixed = ("ABJBJ", "ABJBJ", "ABBJJ")
    origin = sum(Q**i*a[v] for i, v in enumerate(fixed))
    check((origin % 27, origin % 7) == (26, 1))
    increments = [Q**i*(a[w]-a[v]) for i, (v, w) in
                  enumerate(zip(fixed, ("AJBBJ", "ABBJJ", "BABJJ")))]
    check(increments == [1737*78, -1737*78*82*Q, -3*Q**2])
    check([x % 49 for x in increments] == [1, 16, 46])
    check(all(x % 27 == 0 for x in increments))
    other = a["ABJJB"]-a["ABJBJ"]
    check(other % 27 == 0 and other % 49 == 36)
    fixed_counts = Counter({(26, 1): 1})
    for length in range(4, 8):
        prev = fixed_counts
        fixed_counts = Counter()
        for (t, r), count in prev.items():
            for z in a.values():
                fixed_counts[(z+Q*t) % 3**length, (z+r) % 7] += count
        print("fixed cube length, pairs, minimum populated", length,
              len(fixed_counts), min(fixed_counts.values()))
        check(sum(fixed_counts.values()) == 30**(length-3))
    check(len(prev) == 5054 and len(fixed_counts) == 15309 and min(fixed_counts.values()) == 24)

    counts = Counter((x+Q*y+Q**2*z) % (27*49) for x, y, z in product(a.values(), repeat=3))
    check(len(counts) == 27*49 and min(counts.values()) == 7 and max(counts.values()) == 36)
    print("all blocks mod 27*49, min and max", len(counts), min(counts.values()), max(counts.values()))
    span = max(a.values()) - min(a.values())
    triples = Counter(sum(t) for t in combinations_with_replacement(a.values(), 3))
    check(3*span < Q and all(triples[3*v] == 1 for v in a.values()))
    augmented = [0, *a.values()]
    gap = min(abs(x+y+z-3*v) for x, y, z in combinations_with_replacement(augmented, 3)
              for v in augmented if not x == y == z == v)
    check(gap == 3 and 2000*span < Q-1 and 100*max(augmented) < 3*(Q-1))
    print("digit span, distinct triple sums, minimum padded residual", span, len(triples), gap)


if __name__ == "__main__":
    main()
