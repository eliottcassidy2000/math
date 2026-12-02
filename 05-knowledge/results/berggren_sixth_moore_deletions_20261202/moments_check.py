"""Moment sieve and involution-equivariant next-spread census in the F49 chart."""
from collections import Counter
from itertools import permutations


# Encode a+bi, i²=-1, as a+7b using the canonical residues 0,...,6.
K = range(49)


def add(x, y):
    return (x % 7 + y % 7) % 7 + 7 * ((x // 7 + y // 7) % 7)


def multiply(x, y):
    a, b = x % 7, x // 7
    c, d = y % 7, y // 7
    return (a*c - b*d) % 7 + 7 * ((a*d + b*c) % 7)


def conjugate(x):
    return x % 7 + 7 * ((- (x // 7)) % 7)


def negative(x):
    return (-x) % 7 + 7 * ((- (x // 7)) % 7)


def power(x, n):
    value = 1
    for _ in range(n):
        value = multiply(value, x)
    return value


UNIT = tuple(power(16, i) for i in range(8))  # 16 encodes 2+2i.
NORM = [multiply(x, conjugate(x)) for x in K]
DIFFERENCE_NORM = [[NORM[add(x, negative(y))] for y in K] for x in K]
SLOPES = [x for x in K if x and NORM[x] != 1]


def moment_holds(permutation):
    total = 0
    for i, j in enumerate(permutation):
        total = add(total, UNIT[(i+j) % 8])
    return total == 0



def count_offset_profiles(directions):
    translations = {}
    for w in range(8):
        for j in range(8):
            d = UNIT[(j-w) % 8]
            choices = set()
            for c in K:
                intercept = add(conjugate(c), negative(multiply(d, c)))
                if intercept not in (0, add(1, negative(d))):
                    choices.add(multiply(UNIT[w], intercept))
            translations[w, j] = [[add(x, step) for x in K] for step in choices]
    raw_total = 0
    surviving = []
    for p in directions:
        histogram = [1] + [0] * 48
        raw = 1
        for w, j in enumerate(p):
            updated = [0] * 49
            choices = translations[w, j]
            raw *= len(choices)
            for translation in choices:
                for x, count in enumerate(histogram):
                    updated[translation[x]] += count
            histogram = updated
        raw_total += raw
        surviving.append(histogram[0])
    result = raw_total, sum(surviving), min(surviving), max(surviving)
    assert result == (631542741, 12966509, 7889, 34296)
    print("raw and offset-compatible profiles; min and max per permutation", result)

def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def search(symmetry, directions):
    rotation = symmetry == "half-turn"
    reflection_index = int(symmetry == "odd reflection")

    def direction_action(i):
        return (i+4) % 8 if rotation else (reflection_index-i) % 8

    def slope_action(a):
        return negative(a) if rotation else multiply(UNIT[-reflection_index], conjugate(a))

    def center_action(b):
        return b if rotation else conjugate(b)

    def conflict(first, second):
        a, b = first
        c, d = second
        return DIFFERENCE_NORM[a][c] == DIFFERENCE_NORM[b][d]

    def equivariant(p):
        return all(p[direction_action(i)] == direction_action(p[i]) for i in range(8))

    direction_reps = [i for i in range(8) if i <= direction_action(i)]
    slope_reps = [a for a in SLOPES if a <= slope_action(a)]
    options = []
    for a in slope_reps:
        choices = {}
        for b in range(1, 49):
            other = (slope_action(a), center_action(b))
            if other[0] == a and other[1] != b:
                continue
            orbit = tuple(sorted({(a, b), other}))
            if len(orbit) == 2 and conflict(*orbit):
                continue
            if any(NORM[x] in (NORM[y], DIFFERENCE_NORM[y][1]) for x, y in orbit):
                continue
            choices[b] = orbit
        options.append(choices)

    full = tuple(sum(1 << b for b in choices) for choices in options)
    forbidden = {}
    for i, choices in enumerate(options):
        for b, orbit in choices.items():
            forbidden[i, b] = tuple(
                sum(1 << c for c, other in part.items()
                    if any(conflict(left, right) for left in orbit for right in other))
                for part in options)

    # On a direction orbit, one affine line of missing values fixes all its images.
    holes = {}
    for w in direction_reps:
        for out in range(8):
            target = UNIT[(out-w) % 8]
            v = next(x for x in range(1, 49) if power(x, 6) == target)
            cosets = {tuple(sorted(add(c, multiply(t, v)) for t in range(7))) for c in K}
            allowed = []
            for line in sorted(cosets):
                if 0 in line or 1 in line:
                    continue
                if direction_action(w) == w and {center_action(z) for z in line} != set(line):
                    continue
                allowed.append(tuple(
                    sum(1 << b for b, orbit in choices.items()
                        if all(add(multiply(a, UNIT[w]), y) not in line for a, y in orbit))
                    for choices in options))
            holes[w, out] = allowed

    stats = Counter()

    def assign_centers(domains, remaining):
        stats["nodes"] += 1
        if not remaining:
            return True
        i = min(remaining, key=lambda j: domains[j].bit_count())
        others = tuple(j for j in remaining if j != i)
        for b in bit_indices(domains[i]):
            next_domains = list(domains)
            collisions = forbidden[i, b]
            for j in others:
                next_domains[j] &= ~collisions[j]
                if not next_domains[j]:
                    break
            else:
                if assign_centers(next_domains, others):
                    return True
        return False

    def assign_holes(p, domains, depth):
        if depth == len(direction_reps):
            stats["profiles"] += 1
            return assign_centers(domains, tuple(range(len(options))))
        w = direction_reps[depth]
        for allowed in holes[w, p[w]]:
            next_domains = tuple(x & y for x, y in zip(domains, allowed))
            if all(next_domains) and assign_holes(p, next_domains, depth+1):
                return True
        return False

    stats["equivariant"] = sum(equivariant(p) for p in permutations(range(8)))
    for p in directions:
        if equivariant(p):
            stats["directions"] += 1
            if assign_holes(p, full, 0):
                raise AssertionError(("unexpected solution", symmetry, p))
    return tuple(stats[k] for k in ("equivariant", "directions", "profiles", "nodes"))


def main():
    assert len(set(UNIT)) == 8 and all(NORM[u] == 1 for u in UNIT)
    assert len(SLOPES) == 40
    directions = [p for p in permutations(range(8)) if moment_holds(p)]
    assert len(directions) == 1320
    print("unrestricted moment-compatible direction permutations", len(directions))
    count_offset_profiles(directions)
    expected = {
        "half-turn": (384, 40, 25587, 743155),
        "even reflection": (96, 14, 6112, 9811),
        "odd reflection": (384, 58, 29089, 1407762),
    }
    for symmetry, row in expected.items():
        actual = search(symmetry, directions)
        assert actual == row
        print(symmetry, actual, "solutions 0")


if __name__ == "__main__":
    main()
