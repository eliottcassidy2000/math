"""Exact-cover obstruction in PG(3,7) for the three order-four subgroups up to conjugacy."""
from collections import Counter
from itertools import product

Q = 7
FIELD = list(product(range(Q), repeat=2))
ZERO, ONE = (0, 0), (1, 0)


def mul(a, b):
    return ((a[0]*b[0]-a[1]*b[1]) % Q, (a[0]*b[1]+a[1]*b[0]) % Q)


def add(a, b):
    return ((a[0]+b[0]) % Q, (a[1]+b[1]) % Q)


def conj(a):
    return a[0], -a[1] % Q


def norm(a):
    return mul(a, conj(a))[0]


def point(x, y):
    scale = pow(next(v for v in x+y if v), -1, Q)
    return tuple(v*scale % Q for v in x+y)


POINTS = sorted({point(x, y) for x in FIELD for y in FIELD if (x, y) != (ZERO, ZERO)})
INDEX = {p: i for i, p in enumerate(POINTS)}


def affine(a, b):
    return tuple(sorted({INDEX[point(x, add(mul(a, x), mul(b, conj(x))))] for x in FIELD[1:]}))


def possible_lines():
    occupied = set(affine(ZERO, ZERO)) | set(affine(ZERO, ONE))
    # Each retained line covers its eight points and, when affine, its prescribed a-bin.
    rows = {affine(a, b): a for a in FIELD[1:] if norm(a) != 1 for b in FIELD[1:]}
    directions = [(0, 1)]+[(1, t) for t in range(Q)]
    for x, v, b in product(directions, directions, FIELD):
        part = {INDEX[point(x, add(b, mul((t, 0), v)))] for t in range(Q)}
        line = tuple(sorted(part | {INDEX[point(ZERO, v)]}))
        rows[line] = None
    rows = {line: a for line, a in rows.items() if occupied.isdisjoint(line)}
    bins = [a for a in FIELD[1:] if norm(a) != 1]
    labels = dict(zip(bins, range(len(POINTS), len(POINTS)+len(bins))))
    columns = sorted(set(range(len(POINTS)))-occupied) + list(labels.values())
    return rows, labels, columns


def power(perm, k):
    value = list(range(len(perm)))
    for _ in range(k):
        value = [perm[i] for i in value]
    return value


def projective_group():
    identity = list(range(len(POINTS)))
    for h in FIELD[1:]:
        rotation = [INDEX[point(mul(h, p[:2]), mul(conj(h), p[2:]))] for p in POINTS]
        if power(rotation, 4) != identity and power(rotation, 8) == identity:
            break
    reflection = [INDEX[point(conj(p[:2]), conj(p[2:]))] for p in POINTS]
    return rotation, reflection


def orbit_rows(generators, lines, labels):
    remaining = set(lines)
    orbits = []
    while remaining:
        orbit = set()
        pending = [min(remaining)]
        while pending:
            line = pending.pop()
            if line in orbit:
                continue
            orbit.add(line)
            for perm in generators:
                pending.append(tuple(sorted(perm[i] for i in line)))
        remaining -= orbit
        covered = [p for line in orbit for p in line]
        covered.extend(labels[lines[line]] for line in orbit if lines[line] is not None)
        if len(covered) == len(set(covered)):
            orbits.append(covered)
    return orbits


def exact_cover(rows, columns):
    by_column = {c: 0 for c in columns}
    for i, row in enumerate(rows):
        for c in row:
            by_column[c] |= 1 << i
    conflicts = []
    for row in rows:
        conflict = 0
        for c in row:
            conflict |= by_column[c]
        conflicts.append(conflict)
    column_masks = [sum(1 << c for c in row) for row in rows]
    calls = 0

    def solve(available, needed):
        nonlocal calls
        calls += 1
        if not needed:
            return True
        options, fewest = 0, len(rows)+1
        scan = needed
        while scan:
            bit = scan & -scan
            scan ^= bit
            choices = by_column[bit.bit_length()-1] & available
            count = choices.bit_count()
            if count < fewest:
                options, fewest = choices, count
                if not count:
                    return False
        while options:
            bit = options & -options
            options ^= bit
            i = bit.bit_length()-1
            if solve(available & ~conflicts[i], needed & ~column_masks[i]):
                return True
        return False

    found = solve((1 << len(rows))-1, sum(1 << c for c in columns))
    return found, calls


def verify_fourfold(rotation, reflection, lines, labels, columns):
    """A dihedral-invariant rational solution of every unrestricted one-star equation."""
    # Two point indices determine a line; the third coordinate is its orbit multiplicity.
    generators = [(0, 218, 1), (0, 239, 1), (9, 73, 1), (9, 86, 1),
                  (10, 79, 1), (11, 81, 1), (15, 59, 2), (15, 86, 2),
                  (18, 82, 1), (19, 69, 1)]
    rotations = [power(rotation, k) for k in range(8)]
    group = rotations + [[g[i] for i in reflection] for g in rotations]
    weights = Counter()
    for p, q, weight in generators:
        line, = [line for line in lines if p in line and q in line]
        orbit = {tuple(sorted(g[i] for i in line)) for g in group}
        assert len(orbit) == 16 and not weights.keys() & orbit
        for member in orbit:
            weights[member] = weight
    totals = Counter()
    for line, weight in weights.items():
        for p in line:
            totals[p] += weight
        if lines[line] is not None:
            totals[labels[lines[line]]] += weight
    assert totals == dict.fromkeys(columns, 4)
    print(f"fourfold cover: {len(weights)} distinct lines, {sum(weights.values())} copies, "
          f"all {len(columns)} column sums equal four")


def verify_partial_star(lines):
    """Forty-one extra lines grow one marked child's graph degree to 50."""
    pairs = [
        (1, 353), (3, 306), (4, 259), (5, 158), (6, 205), (7, 13),
        (9, 78), (10, 85), (11, 92), (12, 99), (15, 77), (16, 84),
        (17, 91), (18, 98), (20, 63), (22, 76), (24, 90), (27, 62),
        (28, 69), (29, 75), (30, 82), (32, 96), (33, 103), (34, 61),
        (35, 68), (36, 74), (38, 88), (39, 95), (40, 102), (41, 60),
        (42, 67), (45, 87), (46, 94), (48, 59), (49, 66), (50, 72),
        (51, 79), (52, 86), (53, 93), (54, 100), (55, 58),
    ]
    occupied = set(affine(ZERO, ZERO)) | set(affine(ZERO, ONE))
    bins = set()
    for p, q in pairs:
        line, = [line for line in lines if p in line and q in line]
        assert occupied.isdisjoint(line)
        occupied.update(line)
        a = lines[line]
        if a is not None:
            assert a not in bins
            bins.add(a)
    assert len(occupied) == 43*8
    print("one child's closed line star has 43 disjoint lines, total degree 50")


if __name__ == "__main__":
    rotation, reflection = projective_group()
    lines, labels, columns = possible_lines()
    verify_partial_star(lines)
    verify_fourfold(rotation, reflection, lines, labels, columns)
    odd_reflection = [rotation[i] for i in reflection]
    tests = [("cyclic", [power(rotation, 2)]),
             ("Klein, even reflection", [power(rotation, 4), reflection]),
             ("Klein, odd reflection", [power(rotation, 4), odd_reflection])]
    print(f"{len(lines)} candidate lines, {len(columns)} exact-cover columns")
    for name, generators in tests:
        rows = orbit_rows(generators, lines, labels)
        found, calls = exact_cover(rows, columns)
        print(f"{name}: {len(rows)} eligible orbits, {calls} nodes, cover={found}")
        assert not found
