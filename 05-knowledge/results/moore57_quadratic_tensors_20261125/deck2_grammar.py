"""Generate two parity-half charts from their uncolored words; check the 28-sheet repair."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path

from joint_characters import PACKETS, certificate
from three_stars import A, B, IDENTITY, PIVOT, SLOTS, make_chart, routes, symmetric_group_certificate
from translated_slots import check_union, contacts, placement, read_transversal

REPAIRS = ((13,54,0),(3,20,0),(9,52,0),(10,35,2),(5,38,0),(16,37,0),
           (1,53,2),(27,46,2),(11,43,0),(17,41,0),(14,18,1),(29,45,0),
           (26,29,2),(6,25,1),(15,34,0),(23,31,0),(44,55,2),(32,39,6))
WORDS = {(A,B):(1,26,38),(A,PIVOT):(1,26,39),(B,PIVOT):(7,39,27)}
DIRECTORY = Path(__file__).parent


def check_word(chart, b, reference):
    base = make_chart(())
    seen = [set(), set()]
    profiles = defaultdict(int)
    for x, y, z in reference[1:]:
        original = (x - y) % 56
        assert original in SLOTS and original != b and original not in seen[x % 2]
        assert base[original,B][x] == z
        seen[x % 2].add(original)
        profiles[(x-y)%2, (x-z)%2] += 1
    need = Counter((h % 2, base[h,B][0] % 2) for h in SLOTS if h != b)
    assert profiles == need
    # A phase-preserving recoloring sends even and odd copies independently.
    for t in (0, 1):
        loc = {(t - chart[h,A][t]) % 56: h for h in SLOTS}
        assert set(loc) == set(SLOTS) and loc[b] == b
        for old, new in loc.items():
            for j in (A, B):
                assert chart[new,j][t::2] == base[old,j][t::2]


def from_word(b, reference):
    """Color any admissible cyclic word by pairing duplicate and unused colors in each class."""
    cyclic = make_chart(())
    origins = Counter((x-y) % 56 for x, y, z in reference[1:])
    by_phase = defaultdict(list)
    for h in SLOTS:
        if h != b:
            by_phase[h % 2, cyclic[h,B][0] % 2].append(h)
    trades = []
    for group in by_phase.values():
        duplicates = [h for h in group if origins[h] == 2]
        missing = [h for h in group if not origins[h]]
        assert len(duplicates) == len(missing)
        for h, k in zip(duplicates, missing):
            period = gcd(56, h-k, cyclic[h,B][0] - cyclic[k,B][0])
            assert period % 2 == 0
            trades.extend((h, k, t) for t in range(0, period, 2))
    result = make_chart(tuple(trades))
    check_word(result, b, reference)
    stars = placement(result, reference, range(0,56,2))
    assert check_union(result, stars) == 1484
    return result, stars


def build(path=DIRECTORY / "deck2_branch40.txt", repair=True):
    seed, selected = read_transversal(path)
    chart = make_chart(seed)
    b, x = selected[0]
    assert x == 0
    reference = [contacts(chart, h, y) for h, y in selected]
    check_word(chart, b, reference)
    from_word(b, reference)
    raw_stars = placement(chart, reference, range(0,56,2))
    assert len(raw_stars) == 28 and check_union(chart,raw_stars) == 1484
    if not repair:
        return chart, raw_stars
    assert b == 40
    chart = make_chart(seed + REPAIRS)
    stars = placement(chart, reference, range(0,56,2))
    assert set(stars) == {(b, y) for y in range(0,56,2)}
    assert check_union(chart, stars) == 1484
    return chart, stars


if __name__ == "__main__":
    build(DIRECTORY / "deck2_branch2.txt", repair=False)
    chart, stars = build()
    for i, j in combinations((A,B,PIVOT), 2):
        rows = routes(chart,i,j)
        metric = [sum(56 - max(Counter((r[x]-x)%p for x in IDENTITY).values())
                      for r in rows) for p in (2, 7, 56)]
        print((i,j), "row word", WORDS[i,j], symmetric_group_certificate(rows, WORDS[i,j]),
              "phase defects", metric)
    for packet in PACKETS:
        print("Joint minors", certificate(chart,packet))
