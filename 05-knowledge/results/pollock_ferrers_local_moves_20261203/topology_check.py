"""Support-complex homology on all 180 known octahedral five-row exceptions."""

import sys

sys.dont_write_bytecode = True
from moves_check import denominations, missing, octa, tetra


LIMIT = 11579


class SupportEnumerator:
    def __init__(self, shape, slots):
        self.rows = denominations(shape, LIMIT)
        self.reach = [1]
        mask = (1 << (LIMIT + 1)) - 1
        for _ in range(slots):
            layer = 0
            for value in self.rows:
                layer |= self.reach[-1] << value
            self.reach.append(layer & mask)

    def diagrams(self, total, slots, first=0):
        if slots == 0:
            if total == 0:
                yield ()
            return
        if not (self.reach[slots] >> total) & 1:
            return
        for i in range(first, len(self.rows)):
            value = self.rows[i]
            if value * slots > total:
                break
            for tail in self.diagrams(total - value, slots - 1, i):
                yield (i,) + tail

    def faces(self, total, budget):
        faces = set()
        for diagram in self.diagrams(total, budget):
            support = sum(1 << i for i in set(diagram) if i)
            face = support
            while face:
                faces.add(face)
                face = (face - 1) & support
        return faces


def boundary(face):
    left = face
    while left:
        bit = left & -left
        yield face ^ bit
        left ^= bit


def rank(columns):
    pivots = {}
    for word in columns:
        while word:
            top = word.bit_length()
            if top in pivots:
                word ^= pivots[top]
            else:
                pivots[top] = word
                break
    return len(pivots)


def boundary_rank(upper, lower):
    positions = {face: 1 << i for i, face in enumerate(lower)}
    return rank(sum(positions.get(part, 0) for part in boundary(face)) for face in upper)


def strata(faces, levels=8):
    groups = [set() for _ in range(levels + 1)]
    for face in faces:
        groups[face.bit_count() - 1].add(face)
    return groups


def invariants(faces):
    groups = strata(faces)
    ranks = [0] + [boundary_rank(groups[i], groups[i - 1]) for i in range(1, 9)]
    cycles = [len(groups[i]) - ranks[i] for i in range(8)]
    betti = [cycles[i] - ranks[i + 1] for i in range(8)]
    return groups, ranks, cycles, betti


def image_ranks(small, large):
    small_groups, _, cycles, _ = small
    large_groups, ranks, _, _ = large
    return [
        cycles[i] - ranks[i + 1]
        + boundary_rank(large_groups[i + 1], large_groups[i] - small_groups[i])
        for i in range(8)
    ]


def decoded(face, rows):
    return tuple(value for i, value in enumerate(rows) if face & (1 << i))


def facets(faces, rows):
    nonmaximal = set()
    for face in faces:
        nonmaximal.update(boundary(face))
    return sorted(decoded(face, rows) for face in faces - nonmaximal)


def run():
    targets = sorted(missing(octa, 5, LIMIT))
    assert len(targets) == 180 and targets[-1] == LIMIT
    octahedra = SupportEnumerator(octa, 7)
    tetrahedra = SupportEnumerator(tetra, 5)
    records = {name: [] for name in ("minimum", "seven", "tetra")}
    inclusions = []
    for target in targets:
        minimum = 6 if (octahedra.reach[6] >> target) & 1 else 7
        small = octahedra.faces(target, minimum)
        large = octahedra.faces(target, 7) if minimum == 6 else small
        tf = tetrahedra.faces(target, 5)
        assert small and small <= large and tf
        inv_min, inv_seven, inv_t = invariants(small), invariants(large), invariants(tf)
        for name, inv in zip(records, (inv_min, inv_seven, inv_t)):
            records[name].append((target, inv[3]))
        inclusions.append((target, inv_min[3], inv_seven[3], image_ranks(inv_min, inv_seven)))
    expected = {
        "minimum": ((7, 54, 4, 0), (187, 145, 7, 0)),
        "seven": ((2, 45, 66, 4), (182, 58, 697, 9)),
        "tetra": ((4, 151, 30, 0), (184, 921, 47, 0)),
    }
    for name, row in records.items():
        counts = tuple(sum(b[d] > int(d == 0) for _, b in row) for d in range(4))
        totals = tuple(sum(b[d] for _, b in row) for d in range(4))
        assert (counts, totals) == expected[name]
        assert all(not any(b[4:]) for _, b in row)
        first = [next((n for n, b in row if b[d] > int(d == 0)), None) for d in range(4)]
        print(name, "disconnected or positive-rank counts", counts, "total ranks", totals,
              "first", first)
    ranks = tuple(sum(im[d] for _, _, _, im in inclusions) for d in range(4))
    assert ranks == (181, 7, 5, 0)
    assert all(all(0 <= x <= min(y, z) for x, y, z in zip(im, lo, hi))
               for _, lo, hi, im in inclusions)
    print("Minimum to seven: total image ranks", ranks)

    # Faces are sets of actual denomination indices. A retraction fixes the
    # proposed simplex boundary and sends every support to a proper face.
    for target, budget, sphere, relabel in [
        (194, 7, (6, 44, 85), {1: 44, 19: 44, 146: 6}),
        (309, 7, (1, 6, 19), {44: 6, 85: 1, 146: 6, 231: 1}),
        (417, 7, (1, 19, 85, 231), {6: 1, 44: 85, 146: 1}),
        (494, 6, (1, 6, 146), {19: 1, 44: 6, 85: 1, 231: 1, 344: 1, 489: 1}),
        (3507, 7, (1, 6, 44, 146, 2255), {19: 6, 891: 44}),
    ]:
        faces = octahedra.faces(target, budget)
        maximum = facets(faces, octahedra.rows)
        palette = set(sphere)
        for v in sphere:
            assert any(palette - {v} <= set(f) for f in maximum)
        for f in maximum:
            colors = {v if v in palette else relabel.get(v, sphere[0]) for v in f}
            assert colors < palette
        if target == 494:
            filled = (1, 6, 6, 19, 85, 146, 231)
            assert sum(filled) == target and palette <= set(filled)
    assert all(not {6, 44} <= set(f) or f == (6, 44)
               for f in facets(octahedra.faces(194, 7), octahedra.rows))
    seven_required = sorted(missing(octa, 6, LIMIT))
    for target in seven_required:
        maximum = list(map(set, facets(octahedra.faces(target, 7), octahedra.rows)))
        assert bool(set.intersection(*maximum)) == (target != 309)
    assert len(seven_required) == 12

    # Separate the threshold on the 180-height sample from the unrestricted one.
    for engine, budget, expected_first in [
        (octahedra, 7, (6, 25, 192, 954)),
        (tetrahedra, 5, (4, 14, 262)),
    ]:
        earliest = [None] * len(expected_first)
        for target in range(1, max(expected_first) + 1):
            betti = invariants(engine.faces(target, budget))[3]
            for d in range(len(earliest)):
                if earliest[d] is None and betti[d] > int(d == 0):
                    earliest[d] = target
        assert tuple(earliest) == expected_first
    print("Five explicit sphere retractions and unrestricted first heights verified.")
    for engine, budget, target, left_expected, right_expected in [
        (tetrahedra, 5, 23, [(1, 4, 10), (1, 20)], [(1, 20), (4, 10), (4, 20)]),
        (octahedra, 7, 111, [(1, 6, 19, 85), (1, 19, 44)], [(1, 6, 19, 85), (6, 44)]),
    ]:
        left = engine.faces(target, budget)
        right = engine.faces(target + 1, budget)
        assert facets(left, engine.rows) == left_expected
        assert facets(right, engine.rows) == right_expected
        assert all(invariants(side)[3] == [1] + [0] * 7 for side in (left, right))
        assert invariants(left & right)[3] == [2] + [0] * 7
        assert invariants(left | right)[3] == [1, 1] + [0] * 6
    print("Both consecutive-height unions have ranks (1,1) and two-component intersections.")
    return records, inclusions


if __name__ == "__main__":
    run()
