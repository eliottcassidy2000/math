"""All Golay codes invariant on one order-seven conjugacy class of GL(3,2)."""
from collections import Counter
from itertools import combinations, permutations, product


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(len(a)))


def cycles(a):
    remaining = set(range(len(a)))
    while remaining:
        orbit = []
        i = min(remaining)
        while i in remaining:
            remaining.remove(i)
            orbit.append(i)
            i = a[i]
        yield tuple(orbit)


def linear_group():
    group = []
    for a, b, c in permutations(range(1, 8), 3):
        if a ^ b == c:
            continue
        group.append(tuple((a if i & 1 else 0) ^ (b if i & 2 else 0) ^
                           (c if i & 4 else 0) for i in range(8)))
    return sorted(group)


def transpose(a):
    columns = [sum(((a[1 << j] >> i) & 1) << j for j in range(3)) for i in range(3)]
    return tuple((columns[0] if i & 1 else 0) ^ (columns[1] if i & 2 else 0) ^
                 (columns[2] if i & 4 else 0) for i in range(8))


def mask(sites):
    return sum(1 << i for i in sites)


def transport(word, permutation):
    image = 0
    while word:
        bit = word & -word
        image |= 1 << permutation[bit.bit_length() - 1]
        word ^= bit
    return image


def basis(words):
    """Reduced binary rows indexed by descending pivot position."""
    rows = {}
    for w in words:
        for k in sorted(rows, reverse=True):
            if (w >> k) & 1:
                w ^= rows[k]
        if not w:
            continue
        new = w.bit_length() - 1
        for k in rows:
            if (rows[k] >> new) & 1:
                rows[k] ^= w
        rows[new] = w
    return [rows[k] for k in sorted(rows, reverse=True)]


def span(rows):
    words = [0]
    for row in rows:
        words += [w ^ row for w in words]
    return words


def extensions(core):
    """Enumerate all doubly even minimum-eight 12-dimensional extensions."""
    pivots = {w.bit_length() - 1: w for w in core}
    extra = []
    for i in range(24):
        if i in pivots:
            continue
        orthogonal = (1 << i) | sum(((w >> i) & 1) << k for k, w in pivots.items())
        if len(basis(core + extra + [orthogonal])) > len(core) + len(extra):
            extra.append(orthogonal)
    assert len(extra) == 6
    reps, inside = span(extra), span(core)
    usable = {i for i, rep in enumerate(reps) if i and
              all((w ^ rep).bit_count() in (8, 12, 16, 20, 24) for w in inside)}
    spaces = set()
    for triple in combinations(sorted(usable), 3):
        space = frozenset(span(triple))
        if len(space) == 8 and space - {0} <= usable:
            spaces.add(space)
    for space in spaces:
        yield frozenset(w ^ reps[i] for i in space for w in inside)


def special_words(code, action):
    """Recover distinguished octads and dodecads using only group orbits."""
    desired = {8: 21, 12: 14}
    packets = {}
    remaining = {w for w in code if w.bit_count() in desired}
    while remaining:
        w = next(iter(remaining))
        orbit = frozenset(transport(w, g) for g in action)
        assert orbit <= remaining
        remaining -= orbit
        if len(orbit) == desired[w.bit_count()]:
            assert w.bit_count() not in packets
            packets[w.bit_count()] = orbit
    return packets[8], packets[12]


def flag_for_octad(word, action, group, lines):
    stabilizer = [g for g, p in zip(group, action) if transport(word, p) == word]
    points = [x for x in range(1, 8) if all(g[x] == x for g in stabilizer)]
    fixed_lines = [L for L in lines if all({g[x] for x in L} == L for g in stabilizer)]
    assert len(stabilizer) == 8 and len(points) == len(fixed_lines) == 1
    assert points[0] in fixed_lines[0]
    return points[0], fixed_lines[0]


def dodecad_incidence(families, action, group, lines, full):
    by_point, by_line = {}, {}
    for family in families:
        for word in family:
            if word > (full ^ word):
                continue
            stabilizer = [g for g, p in zip(group, action)
                          if transport(word, p) in (word, full ^ word)]
            assert len(stabilizer) == 24
            points = [x for x in range(1, 8) if all(g[x] == x for g in stabilizer)]
            planes = [L for L in lines if all({g[x] for x in L} == L for g in stabilizer)]
            assert len(points) + len(planes) == 1
            if points:
                by_point[points[0]] = word
            else:
                by_line[planes[0]] = word
    assert len(by_point) == len(by_line) == 7
    for point, a in by_point.items():
        for line, b in by_line.items():
            overlap = (a & b).bit_count()
            assert min(overlap, 12 - overlap) == (6 if point in line else 3)


def petersen_splits(grid, group, action):
    rotations = {g: perm[0] for g, perm in zip(group, action) if g[1] == 1}
    axes = [g for g in rotations if sorted(map(len, cycles(g))) == [1, 1, 2, 4]
            and g < inverse(g)]
    assert len(axes) == 3
    recovered = set()
    for code in grid.values():
        enabled = []
        pentagon_dimensions = []
        generators = basis(code)
        for axis, quarter in enumerate(axes):
            half = compose(quarter, quarter)
            pairs = {mask([i, rotations[compose(g, half)]]) for g, i in rotations.items()}
            faces = {mask(rotations[compose(g, h)] for h in
                          (tuple(range(8)), quarter, half, inverse(quarter))) for g in rotations}
            assert (len(pairs), len(faces)) == (12, 6)
            pentagon_words = sum(all((w & p) in (0, p) for p in pairs) for w in code)
            pentagon_dimensions.append(pentagon_words.bit_length() - 1)
            face_words = [w for w in code if all((w & f) in (0, f) for f in faces)]
            for blocks, constant_count in ((pairs, pentagon_words), (faces, len(face_words))):
                blocks = sorted(blocks)
                projected = [sum(((w & f).bit_count() % 2) << i for i, f in enumerate(blocks))
                             for w in generators]
                assert (1 << len(basis(projected))) * constant_count == 1 << len(blocks)
            if len(face_words) == 2:
                continue
            enabled.append((axis, len(face_words)))
            weights = Counter(w.bit_count() // 4 for w in face_words)
            if len(face_words) == 32:
                assert pentagon_words == 64 and weights == {0: 1, 2: 15, 4: 15, 6: 1}
            else:
                assert len(face_words) == 16 and pentagon_words == 32
                assert weights == {0: 1, 2: 3, 3: 8, 4: 3, 6: 1}
        assert len(enabled) == 1
        assert sorted(pentagon_dimensions) == ([4, 5, 6] if enabled[0][1] == 16 else [3, 3, 6])
        recovered.add(enabled[0])
    assert recovered == set(product(range(3), (16, 32)))


def main():
    group = linear_group()
    u = next(g for g in group if sorted(map(len, cycles(g))) == [1, 7])
    sites = sorted({compose(compose(g, u), inverse(g)) for g in group})
    action = [tuple(sites.index(compose(compose(g, x), inverse(g))) for x in sites)
              for g in group]
    assert len(set(action)) == 168 and len(sites) == 24
    rotations = [p for g, p in zip(group, action) if g[1] == 1]
    assert len(rotations) == len({p[0] for p in rotations}) == 24
    orbit_list = list(cycles(action[group.index(u)]))
    fixed = [c[0] for c in orbit_list if len(c) == 1]
    sevens = [c for c in orbit_list if len(c) == 7]
    assert len(fixed) == len(sevens) == 3
    lines = {frozenset((a, b, a ^ b)) for a, b in combinations(range(1, 8), 2)}
    full = (1 << 24) - 1
    grid = {}
    ranks = Counter()
    for matching in permutations(sevens):
        octads = [mask((i,) + orbit) for i, orbit in zip(fixed, matching)]
        core = basis(transport(w, g) for g in action for w in octads)
        ranks[len(core)] += 1
        if len(core) > 12:
            continue
        assert len(core) == 9
        completions = list(extensions(core))
        assert len(completions) == 2
        for code in completions:
            assert Counter(w.bit_count() for w in code) == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
            code_basis = basis(code)
            assert all(transport(w, g) in code for w in code_basis for g in action)
            octs, dodecs = special_words(code, action)
            assert set(span(basis(octs))) == set(span(core))
            assert len(basis(dodecs)) == 4 and len(basis(octs | dodecs)) == 12
            assert {full ^ w for w in dodecs} == dodecs
            assert len({flag_for_octad(w, action, group, lines) for w in octs}) == 21
            assert {(w & o).bit_count() for w in dodecs for o in octs} == {4}
            columns = Counter(tuple((w >> i) & 1 for w in sorted(dodecs)) for i in range(24))
            assert len(columns) == 8 and set(columns.values()) == {3}
            grid[octs, dodecs] = code
    assert ranks == {9: 3, 17: 3}
    oct_families = {o for o, d in grid}
    dod_families = {d for o, d in grid}
    assert len(oct_families) == 3 and len(dod_families) == 2
    assert set(grid) == set(product(oct_families, dod_families))
    dodecad_incidence(dod_families, action, group, lines, full)
    petersen_splits(grid, group, action)
    for (o, d), (p, e) in combinations(grid, 2):
        dimension = 9 if o == p else 4 if d == e else 1
        intersection = grid[o, d] & grid[p, e]
        assert len(intersection) == 1 << dimension
        octad_count = sum(w.bit_count() == 8 for w in intersection)
        shared_minima = 1104 + 128 * octad_count + 24 * len(intersection)
        assert shared_minima == {9: 24528, 4: 1488, 1: 1152}[dimension]
    power = tuple(sites.index(compose(x, x)) for x in sites)
    duality = tuple(sites.index(transpose(x)) for x in sites)
    def move(family, g):
        return frozenset(transport(w, g) for w in family)
    assert all(move(o, power) in oct_families - {o} for o in oct_families)
    assert all(move(d, power) == d for d in dod_families)
    assert all(move(d, duality) in dod_families - {d} for d in dod_families)
    print("Six fixed-octad matchings give three rank-9 cores and three rank-17 exclusions.")
    print("Exactly six labelled Golay codes: three flag-octad families by two dodecad families.")
    print("The 21 flag octads and seven complementary dodecad pairs have joint rank 12.")
    print("Intersections of different codes have ranks 9, 4 or 1; power and duality permute the grid.")
    print("Balanced dodecad overlap recovers all 21 Fano incidences between the two seven-sets.")
    print("Corresponding Leech lattices share 24528, 1488 or 1152 minimum vectors.")
    print("A unique Petersen split marking supports 16 or 32 patterns; its axis and count identify the code.")


if __name__ == "__main__":
    main()
