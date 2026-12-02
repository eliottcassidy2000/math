"""Exact signed-unit clock covers. Run with Python 3, without dependencies."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def folded(x, modulus):
    return min(x % modulus, -x % modulus)


def check(test):
    if not test:
        raise AssertionError("clock replay failed")


def combine(masks):
    result = 0
    for mask in masks:
        result |= mask
    return result


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


class Clock:
    def __init__(self, p, depth):
        self.p = p
        self.n = p**depth
        self.units = [u for u in range(1, self.n // 2 + 1) if u % p]
        self.size = len(self.units)
        self.full = (1 << self.size) - 1
        index = {u: i for i, u in enumerate(self.units)}
        short = [a for a in self.units if 2 * p * a < self.n]
        self.masks = []
        parent_labels = {}
        for i, speed in enumerate(self.units):
            inverse = pow(speed, -1, self.n)
            self.masks.append(sum(1 << index[folded(a * inverse, self.n)] for a in short))
            parent = folded(speed, self.n // p)
            parent_labels[parent] = parent_labels.get(parent, 0) | (1 << i)
        self.parents = tuple(parent_labels.values())
        check(all(mask.bit_count() * p == self.size for mask in self.masks))
        check(all(parent.bit_count() == p for parent in self.parents))

    def census(self, count):
        totals = Counter()
        witness = None
        for indices in combinations(range(self.size), count):
            if combine(self.masks[i] for i in indices) != self.full:
                continue
            chosen = sum(1 << i for i in indices)
            standard = any(chosen & parent == parent for parent in self.parents)
            totals[standard] += 1
            if witness is None and not standard:
                witness = tuple(self.units[i] for i in indices)
        return (totals[True], totals[False], witness)

    def exotic_one_extra(self):
        """Find a cover with at most p+1 speeds containing no full parent fiber."""
        masks, full, p = self.masks, self.full, self.p
        mask_size = self.size // p
        visits = 0

        def search(chosen, used, doubled, available, left):
            nonlocal visits
            visits += 1
            if used == full:
                return chosen
            missing = full ^ used
            spare = left * mask_size - missing.bit_count()
            if left == 0 or spare < 0:
                return 0

            # Every additional row must avoid a third hit in a fiber.
            # At most 'spare' future incidences can land on already covered clocks.
            candidates = 0
            costs = []
            for bit in bits(available):
                mask = masks[bit.bit_length() - 1]
                cost = (mask & used).bit_count()
                if mask & doubled or cost > spare:
                    continue
                candidates |= bit
                costs.append(cost)
            if len(costs) < left or sum(sorted(costs)[:left]) > spare:
                return 0

            # Incidence is symmetric in the speed and clock numerator.
            options = candidates
            for point in bits(missing):
                incident = masks[point.bit_length() - 1] & candidates
                if not incident:
                    return 0
                if incident.bit_count() < options.bit_count():
                    options = incident
            for bit in bits(options):
                candidates ^= bit
                new_chosen = chosen | bit
                if any(new_chosen & parent == parent for parent in self.parents):
                    continue
                mask = masks[bit.bit_length() - 1]
                solution = search(new_chosen, used | mask, doubled | (used & mask),
                                  candidates, left - 1)
                if solution:
                    return solution
            return 0

        # Multiplying all speeds by one inverse preserves coverage and parent fibers.
        solution = search(1, masks[0], 0, full ^ 1, p)
        return tuple(u for i, u in enumerate(self.units) if solution >> i & 1), visits


def check_abstract():
    # All transversals of C_4 x C_3 modulo C_3, with D of sizes 1, 2, or 4.
    group = tuple(product(range(4), range(3)))
    complements = list(combinations(group, 3))
    period_counts = Counter()
    for section in product(range(3), repeat=4):
        d = sum(all(section[(x + z) % 4] == section[x] for x in range(4)) for z in range(4))
        actual = 0
        for b in complements:
            sums = {((x + y) % 4, (section[x] + j) % 3) for x in range(4) for y, j in b}
            if len(sums) == 12:
                actual += 1
        check(actual == 4 * d**2)
        period_counts[d] += 1
    return sorted(period_counts.items())



def cross_parent_disjoint(clock):
    """Normalize the first speed to 1, which samples every pair ratio."""
    modulus = clock.n // clock.p
    return [w for w, mask in zip(clock.units, clock.masks)
            if folded(w, modulus) != 1 and not (mask & clock.masks[0])]


def mixed_clock_test(p, depth):
    """Check every signed speed subset with at most p active rows in a small shell."""
    n = p**depth
    speeds = list(range(1, n // 2 + 1))
    times = [u for u in speeds if u % p]
    full = (1 << len(times)) - 1
    masks = {s: sum(1 << i for i, t in enumerate(times) if 2 * p * folded(s * t, n) < n)
             for s in speeds}
    active = [s for s in speeds if masks[s]]
    check(all(masks[s].bit_count() * p == len(times) for s in active))
    tested = 0
    for size in range(1, p + 1):
        for rows in combinations(active, size):
            covers = combine(masks[s] for s in rows) == full
            common_power = 1
            while all(s % (p * common_power) == 0 for s in rows):
                common_power *= p
            mod = n // common_power
            normalized = [s // common_power for s in rows]
            short = {folded(s, mod // p) for s in normalized}
            long = {folded(s, mod) for s in normalized}
            predicted = (len(rows) == p and all(s % p for s in normalized)
                         and len(short) == 1 and len(long) == p)
            check(covers == predicted)
            tested += 1
    return tested


def rank_over_rationals(rows):
    basis = {}
    for row in rows:
        remainder = list(map(Fraction, row))
        for pivot, earlier in sorted(basis.items()):
            multiple = remainder[pivot]
            remainder = [x - multiple * y for x, y in zip(remainder, earlier)]
        pivot = next((i for i, x in enumerate(remainder) if x), None)
        if pivot is not None:
            scale = remainder[pivot]
            basis[pivot] = [x / scale for x in remainder]
    return len(basis)


def check_triple_relations(depth):
    p = 7
    n = p**depth
    parent = n // p
    speeds = [1 + j * parent for j in range(p)] + [2]
    rows = []
    triples = list(combinations(range(8), 3))
    for indices in triples:
        witnesses = {}
        for coeffs in product(range(-3, 4), repeat=3):
            value = sum(c * speeds[i] for i, c in zip(indices, coeffs)) % n
            if value % parent == 0:
                witnesses.setdefault(value // parent, coeffs)
        check(set(witnesses) == set(range(7)))
        row = [0] * 8
        for i, c in zip(indices, witnesses[1]):
            row[i] = c
        check(sum(c * w for c, w in zip(row, speeds)) % n == parent)
        rows.append(row)
    rank = rank_over_rationals(rows)
    check(rank >= 6)
    return len(triples) * 6, rank


def template_covers(p, h, slopes, digits):
    modulus = p**h
    radius = Fraction(1, 2 * p)
    for u in range(1, modulus):
        if u % p == 0:
            continue
        offsets = [Fraction(d * u, modulus) for d in digits]
        endpoints = {Fraction(0), Fraction(1)}
        for a, offset in zip(slopes, offsets):
            for j in range(abs(a)):
                for sign in (-1, 1):
                    endpoints.add(((sign * radius - offset + j) / a) % 1)
        cuts = sorted(endpoints)
        probes = cuts + [(x + y) / 2 for x, y in zip(cuts, cuts[1:])]
        for t in probes:
            phases = [(a * t + offset) % 1 for a, offset in zip(slopes, offsets)]
            if all(min(x, 1 - x) > radius for x in phases):
                return False
    return True

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--deep", action="store_true", help="include the denominator 7^5")
    args = parser.parse_args()
    print("abstract sections by period order", check_abstract())
    check(6 * 84**3 < 11 * 3**12)
    for depth in (2, 5, 8):
        print("triple digit certificates, depth, nonzero targets, rank",
              depth, *check_triple_relations(depth))
    templates = [
        (7, 1, [1] * 7 + [2], list(range(7)) + [0], True),
        (7, 1, [1, 2, 3, 4, 5, 6, 8, 10], [0] * 8, False),
        (3, 2, [1, 1, 2, 1], [0, 1, 1, 2], False),
    ]
    for p, h, slopes, digits, expected in templates:
        actual = template_covers(p, h, slopes, digits)
        check(actual == expected)
        print("closed circle template, prime, height, slopes, result", p, h, slopes, actual)
    for p, depth in [(3, 3), (3, 4), (5, 2)]:
        print("mixed active sets, prime, depth, tested", p, depth, mixed_clock_test(p, depth))
    for p, depth, hostile in [(3, 2, None), (3, 3, 5), (3, 4, None),
                              (5, 2, 3), (5, 3, None), (5, 4, None),
                              (7, 2, 4), (7, 3, None), (7, 4, None), (11, 3, None)]:
        clock = Clock(p, depth)
        disjoint = cross_parent_disjoint(clock)
        check((disjoint[0] if disjoint else None) == hostile)
        check(all(mask & clock.masks[0] == 0 for w, mask in zip(clock.units, clock.masks)
                  if w != 1 and folded(w, clock.n // p) == 1))
        print("cross-parent disjoint ratios, prime, depth, count, first", p, depth,
              len(disjoint), disjoint[:1])
    c = Clock(7, 2)
    for count, expected in [(7, (3, 0)), (8, (42, 0)), (9, (273, 175))]:
        result = c.census(count)
        check(result[:2] == expected)
        print("49, speeds, covers containing a full fiber, others, first other", count, result)
    cases = [(3, 3, True), (3, 4, False), (5, 2, True), (5, 3, False),
             (7, 2, False), (7, 3, False), (7, 4, False),
             (11, 2, False), (13, 2, False)]
    if args.deep:
        cases.append((7, 5, False))
    for p, depth, exists in cases:
        witness, visits = Clock(p, depth).exotic_one_extra()
        check(bool(witness) == exists)
        print("one-extra search, prime, depth, nodes, witness", p, depth, visits, witness)
    speeds = (1, 6, 8, 13, 15, 20, 22, 7, 14, 21, 28, 35, 42)
    for depth, expected in [(1, 0), (2, 0), (3, 24)]:
        n = 7**depth
        good = [t for t in range(1, n) if t % 7 and all(14 * folded(t * s, n) >= n for s in speeds)]
        check(len(good) == expected)
        print("13-speed example, modulus, safe primitive ticks, first", n, len(good), good[:1])


if __name__ == "__main__":
    main()
