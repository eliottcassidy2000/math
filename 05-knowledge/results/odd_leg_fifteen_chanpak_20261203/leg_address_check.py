"""Check exact odd-leg addresses and simultaneous figurate/tournament edits."""
from fractions import Fraction
from switch_check import count_at_apex, synchronized
from pathlib import Path
import sys


PACKETS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKETS / "chanpak_absolute_entropy_27_31_33"))
from tail_targets import (Kernel, endpoint_factor, extend, inversions, path_counts,
                          profiles, signature, switched)


def address(n, cut, closed=True):
    """Locate n among the exact cuts 3**k * cut."""
    point = Fraction(n) / cut
    level = 0
    while point < 1 or (point == 1 and not closed):
        point *= 3
        level -= 1
    while point > 3 or (point == 3 and closed):
        point /= 3
        level += 1
    return 7 + 2 * level


def verify_addresses():
    for n in range(191, 1701, 2):
        lower = max(Fraction(7, 3), Fraction(n, 243))
        upper = min(Fraction(7), Fraction(n, 81))
        assert lower < upper
        cut = (lower + upper) / 2
        assert address(n, cut) == address(n, cut, False) == 15

    for cut, closed in [(Fraction(7), True), (Fraction(7, 3), False),
                        (Fraction(5), True), (Fraction(5), False)]:
        assert address(7, cut, closed) == 7
        assert [address(7 * 3**j, cut, closed) for j in range(6)] == list(range(7, 18, 2))
        assert address(2**32 + 1, cut, closed) >= 43
        for n in (1, 3, 5, 7, 15, 19):
            track = [address(n * 5**j, cut, closed) for j in range(36)]
            for i, h in enumerate(track):
                assert address(3 * n * 5**i, cut, closed) == h + 2
                if i:
                    assert h - track[i-1] in (2, 4)
                for j in range(i):
                    r = i-j
                    count = (h-track[j]) // 2 - r
                    # |count - r(log_3(5)-1)| < 1, exponentiated exactly.
                    assert 3**(r + count-1) < 5**r < 3**(r + count+1)
    print("755 possible ordered row-15 targets; five-join discrepancies below one")


def verify_small_tournaments():
    triangle = (2, 4, 1)
    five = (2, 4, 9, 3)
    paley = tuple(sum(1 << ((i+d) % 7) for d in (1, 2, 4)) for i in range(7))
    joined = tuple(r | (7 << 7) for r in paley) + tuple(r << 7 for r in triangle)
    counts = [path_counts(rows)[0][-1] for rows in (triangle, five, paley, joined)]
    assert counts == [3, 5, 189, 567]
    print("direct path counts", counts)


def sole_exit_apex(body, mark):
    n = len(body)
    return tuple(row | (0 if i == mark else 1 << n) for i, row in enumerate(body)) + (1 << mark,)


def direct_root_edit():
    body = (450, 36, 393, 739, 719, 469, 134, 258, 90, 487)
    counts = []
    boards = []
    for mask in (953, 953 ^ (1 << 5)):
        rows = tuple(row | (0 if mask & (1 << i) else 1 << 10)
                     for i, row in enumerate(body)) + (mask,)
        counts.append(path_counts(rows)[0][-1])
        boards.append(rows)
    assert counts == [31271, 31273]
    synchronized(3, *boards, counts)
    print("leg 3, 11 vertices, H 31271 -> 31273, direct subset count")


def check_edits():
    # Entries give the leg, both core orientations, root, six-site-or-smaller
    # right seed with apex last, and binary tail word.
    entries = [
        (13, (2, 16, 11, 131, 77, 31, 47, 119), (2, 16, 11, 163, 77, 23, 47, 119),
         1, (0, 1), 411723),
        (19, (106, 28, 89, 112, 97, 70, 2), (106, 28, 73, 112, 101, 70, 2),
         6, (10, 60, 57, 48, 33, 1), 145146),
        (21, (54, 124, 120, 81, 96, 72, 1), (54, 124, 120, 81, 96, 8, 33),
         4, (2, 12, 9, 1), 2470827),
    ]
    more = [
        (5, ((14, 60, 56, 48, 33, 1), (6, 60, 56, 49, 33, 1), 5),
         (502, 508, 280, 497, 480, 452, 388, 4, 128), 8, 4),
        (9, ((118, 124, 120, 17, 96, 72, 8), (118, 124, 120, 1, 104, 72, 8), 6),
         (2038, 2044, 2040, 2017, 1992, 976, 896, 768, 512, 1024, 480), 10, 19),
        (11, ((90, 60, 121, 112, 96, 65, 2), (90, 60, 121, 80, 96, 73, 2), 6),
         (478, 508, 504, 496, 352, 449, 128, 272, 64), 8, 208),
        (15, ((38, 60, 56, 17, 33, 8), (38, 60, 40, 17, 37, 8), 5),
         (958, 1020, 952, 1008, 928, 960, 405, 256, 512, 192), 7, 1031),
        (23, ((94, 108, 120, 112, 34, 65, 16), (94, 76, 120, 112, 34, 67, 16), 4),
         (32, 5, 33, 7, 15, 154, 63, 95), 0, 30560),
        (25, ((38, 60, 24, 49, 33, 4), (38, 52, 24, 51, 33, 4), 5),
         (1018, 1020, 1009, 980, 992, 456, 384, 256, 512, 224), 9, 26068),
    ]
    entries.extend((leg, *core, sole_exit_apex(body, mark), word)
                   for leg, core, body, mark, word in more)
    for leg, upper, lower, root, board, word in entries:
        # Compute coefficients only on the small boards.
        hu, ru, eu, *_ = profiles(upper)[root]
        hl, rl, el, *_ = profiles(lower)[root]
        assert (hu, ru) == (hl, rl)
        kernel = Kernel(upper, lower, root, hu, ru, el, el-eu)
        assert kernel.diff == 2 and endpoint_factor(kernel) is not None
        seed = signature(board, profiles(board)[-1])
        assert seed.starts == 1
        transfer = seed.transfer(kernel)
        low_count = transfer.height(word, inversions(word))
        high_count = low_count + transfer.gap
        # Construct the full outgoing rows and verify that only one arc differs.
        ends = list(switched(board, word, kernel))
        assert sum((a ^ b).bit_count() for a, b in zip(*ends)) == 2
        assert len(ends[0]) == len(upper) + len(extend(board, word))
        apex = len(upper) + len(board) - 1
        blocks = [tuple(range(len(upper))), tuple(range(len(upper), apex))]
        blocks.extend((i,) for i in range(apex+1, len(ends[0])))
        assert [count_at_apex(rows, apex, blocks) for rows in ends] == [high_count, low_count]
        for rows in ends:
            for i, row in enumerate(rows):
                assert not (row & (1 << i))
                assert all(((row >> j) ^ (rows[j] >> i)) & 1 for j in range(i))

        synchronized(leg, ends[1], ends[0], (low_count, high_count))
        other_leg = (leg**2-1)//2
        a, b, c = 6*leg, 6*other_leg, 6*(other_leg+1)
        before = (a-1, b-1, c+1)
        after = (a+1, b+1, c-1)
        def tetrahedron(x):
            return x*(x*x-1)//6
        def octahedron(x):
            return x*(2*x*x+1)//3
        tetra_sum = sum(map(tetrahedron, before))
        assert tetra_sum == sum(map(tetrahedron, after))
        assert (sum(map(octahedron, before)), sum(map(octahedron, after))) == (low_count, high_count)
        print(f"leg {leg}, {len(ends[0])} vertices, H {low_count} -> {high_count}, "
              f"fixed tetrahedral sum {tetra_sum}")


def neighborhood_degrees(rows):
    degrees = [row.bit_count() for row in rows]
    return sorted((degrees[i], tuple(sorted(d for j, d in enumerate(degrees) if row >> j & 1)))
                  for i, row in enumerate(rows))


def check_two_arc_rows():
    sys.path.insert(0, str(PACKETS / "chanpak_gap_star_ports_20261122"))
    from itertools import combinations
    from replay import count_from_profile, flipped, profile, star_rows

    entries = [
        (7, (4, 17, 34, 7, 45, 75, 31), 8, 16, 22000),
        (17, (2, 24, 67, 21, 37, 15, 59), 49, 41, 1765512),
    ]
    for leg, body, first, last, suffix in entries:
        boards = [star_rows(body, tags, 0, suffix) for tags in (first, last)]
        counts = [count_from_profile(profile(body, tags), 0, suffix) for tags in (first, last)]
        assert (first ^ last).bit_count() == 2 and first.bit_count() == last.bit_count()
        assert sum((a ^ b).bit_count() for a, b in zip(*boards)) == 4
        apex = len(boards[0])-1
        blocks = [tuple(range(len(body)))] + [(i,) for i in range(len(body), apex)]
        assert [count_at_apex(rows, apex, blocks) for rows in boards] == counts
        synchronized(leg, *boards, counts)
        target = neighborhood_degrees(boards[1])
        for i, j in combinations(range(len(boards[0])), 2):
            assert neighborhood_degrees(flipped(boards[0], i, j)) != target
        b = (leg*leg-1)//2
        before, after = (6*leg-1, 6*b-1, 6*b+7), (6*leg+1, 6*b+1, 6*b+5)
        assert [sum(x*(2*x*x+1)//3 for x in indices) for indices in (before, after)] == counts
        tetra = sum(x*(x*x-1)//6 for x in before)
        assert tetra == sum(x*(x*x-1)//6 for x in after)
        print(f"leg {leg}, {len(boards[0])} vertices, two arcs, H {counts}, fixed tetrahedral sum {tetra}")


if __name__ == "__main__":
    verify_addresses()
    verify_small_tournaments()
    direct_root_edit()
    check_edits()
    check_two_arc_rows()
