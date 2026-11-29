"""Check the C24 root test by cycle types, then read the actual five-site flags."""
from fractions import Fraction
from itertools import permutations
from math import lcm
from pathlib import Path
from runpy import run_path


def cycle_partitions(total, maximum):
    if total == 0:
        yield ()
        return
    for length in range(1, min(total, maximum) + 1):
        for rest in cycle_partitions(total - length, length):
            yield (length, *rest)


def allowed(fixed, pairs):
    return pairs > 0 and pairs % 4 == 0 and (fixed >= 3 or pairs >= 12)


def check_cycle_types():
    for size in range(1, 41):
        realized = set()
        for lengths in cycle_partitions(size, size):
            if lcm(*lengths) == 24:
                pairs = sum(n // 2 for n in lengths if n in (8, 24))
                realized.add(pairs)
        assert realized == {t for t in range(size // 2 + 1) if allowed(size - 2*t, t)}
    # For a prescribed involution (01)(23)(45)(67), fix the first cycle entry.
    words = ((0, *tail) for tail in permutations(range(1, 8)))
    roots = sum(all((word[j] ^ 1) == word[j + 4] for j in range(4)) for word in words)
    assert roots == 48
    assert roots * 2 // 8 == 12
    print("C24 criterion agrees with all permutation cycle partitions through 40.")
    print("On the 11 flags: 96 generators, 12 cyclic subgroups.")


def five_site_owners():
    prior = Path(__file__).resolve().parents[1] / 'torsion_thresholds_square_sum_20261129' / 'replay.py'
    owners, partition, reflect, arcs = run_path(str(prior))['flags'](5)
    assert arcs[0, 2] == 0 and (4 ^ 5) == 1
    profiles = {mask: (owners[mask][0], owners[mask][2]) for mask in (4, 5, 6, 13)}
    assert profiles == {4: (9, 1), 5: (9, 3), 6: (11, 3), 13: (13, 3)}
    for label, (mass, fixed) in profiles.items():
        receiver = mass * fixed % 8
        for flank in (9, 11, 5, 55):
            new_fixed = flank * fixed
            new_pairs = (flank*flank*mass - new_fixed) // 2
            assert allowed(new_fixed, new_pairs) == (flank % 8 == receiver)
        print(f"mask {label}: mass {mass}, blue {fixed}, flank residue {receiver} modulo 8")

    def orbits(owner, size):
        return [tuple(sorted({x, reflect(x)})) for x in sorted(partition)
                if partition[x] == owner and x <= reflect(x) and len({x, reflect(x)}) == size]

    for source, dest, expected in [(4, 6, (3, 1)), (5, 6, (1, 2)), (6, 13, (2, 2))]:
        radii = []
        for size in (1, 2):
            left, right = orbits(source, size), orbits(dest, size)
            # Reflection is an isometry; either member of a target pair can
            # be chosen for the representative, forcing its mate's image.
            radius = min(max(min((x[0] ^ z).bit_count() for z in y)
                             for x, y in zip(left, selection))
                         for selection in permutations(right, len(left)))
            radii.append(radius)
        assert tuple(radii) == expected
        print(f"Minimum radii on fixed flags and pairs for {source} -> {dest}: {radii}")


def atlas_proportion():
    # Centralizer sizes in class order 24A through 24J (Monster ATLAS).
    centralizers = (6912, 4608, 3456, 2304, 1152, 864, 864, 576, 384, 288)
    proportion = Fraction(1, centralizers[6]) / sum(Fraction(1, z) for z in centralizers)
    assert proportion == Fraction(16, 167)
    print("Fraction of Monster order-24 elements powering to 2A:", proportion)
    for group, eligible, other, expected in (
        ("Baby Monster", 17496, 11664, Fraction(2, 5)),
        ("Monster", 2834352, 56687040, Fraction(20, 21)),
    ):
        proportion = Fraction(other, eligible + other)
        assert proportion == expected
        print(f"Fraction of {group} nines admitting an order-27 cube root: {proportion}")


if __name__ == '__main__':
    check_cycle_types()
    five_site_owners()
    atlas_proportion()
