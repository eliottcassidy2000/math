"""Construct the A002061 and septuple tournaments and verify their eight marked edits."""
import argparse
from itertools import combinations
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESULTS / "chanpak_gap_star_ports_20261122"))
from replay import count_from_profile, p as inversions, profile, star_rows
sys.path.insert(0, str(RESULTS / "odd_leg_fifteen_chanpak_20261203"))
from switch_check import count_at_apex

# Bits in the following masks mark the core vertices that BEAT the apex.
LOW = ((470,508,504,497,480,449,384,256,0), 407)
HIGH = ((406,492,504,497,162,321,401,288,16), 234)
MAP = (1,2,3,0,6,4,7,5,8)  # low-frame vertex -> native high-frame vertex
FLIPS = {(1,9), (1,3), (3,4), (3,7), (4,7), (5,8), (6,9), (8,9)}


def sequence(n):
    return n*(n-1)+1


def core_tags(data):
    body, incoming = data
    return body, ((1 << len(body)) - 1) ^ incoming


def registers(data):
    body, tags = core_tags(data)
    raw = profile(body, tags)
    h, z, starts, ends, base = raw
    return raw, (base, h, h+sum(ends), h+sum(starts), z)


def deficit(x):
    occupied = [i for i in range(x.bit_length()) if x >> i & 1]
    return (x & 1) + sum((1 << (j-i-1)) + (j == i+1)
                         for i,j in combinations(occupied,2))


def relabel_high():
    rows, incoming = HIGH
    body = tuple(sum((rows[old] >> j & 1) << k for k,j in enumerate(MAP)) for old in MAP)
    q = sum((incoming >> j & 1) << k for k,j in enumerate(MAP))
    return body, q


def build(data, x, y):
    body, tags = core_tags(data)
    rows = star_rows(body, tags, x, y)
    start = x.bit_length()
    stop = start + len(body)
    apex = len(rows)-1
    blocks = [(i,) for i in range(start)] + [tuple(range(start, stop))]
    blocks.extend((i,) for i in range(stop, apex))
    return rows, count_at_apex(rows, apex, blocks)


def rooted_distance():
    # Count permutations carrying the fixed apex to itself with cost at most eight.
    first, last = [star_rows(*core_tags(core), 0, 0) for core in (LOW,HIGH)]
    histogram = [0]*9

    def visit(order, used, cost):
        i = len(order)
        if i == 9:
            histogram[cost] += 1
            return
        for j in range(9):
            if j in used:
                continue
            debt = cost + ((first[i] >> 9 ^ last[j] >> 9) & 1)
            debt += sum((first[i] >> u ^ last[j] >> v) & 1 for u,v in enumerate(order))
            if debt <= 8:
                visit(order+[j], used | {j}, debt)
    visit([], set(), 0)
    assert histogram == [0]*8 + [4]
    return histogram


def check():
    aligned = relabel_high()
    first, last = [star_rows(*core_tags(core), 0, 0) for core in (LOW, aligned)]
    assert {(i,j) for i,j in combinations(range(10),2)
            if (first[i]>>j ^ last[i]>>j) & 1} == FLIPS
    records = [registers(core) for core in (LOW, aligned)]
    assert records[0][1] == (507,19,1698,591,2048)
    assert records[1][1] == (3549,625,7620,6270,14336)
    assert registers(((2,0),2))[1] == (3,1,3,3,4)
    for x in range(2,1025,2):
        debt = deficit(x)
        assert debt == x-inversions(x)
        target = sequence(64*x+23)
        expected = (target-38*debt, 7*target-1250*debt)
        assert tuple(count_from_profile(raw,x,2*x) for raw,_ in records) == expected
        assert 625*expected[0] - 19*expected[1] == 492*target
        assert (expected[1]==7*expected[0]) == (x & (x-1)==0)
    for x in (2,4,6,10,16,30,64,1024):
        lower, upper = [build(core,x,2*x) for core in (LOW,aligned)]
        assert tuple(count for _,count in (lower,upper)) == tuple(
            count_from_profile(raw,x,2*x) for raw,_ in records)
        assert sum((a^b).bit_count() for a,b in zip(lower[0],upper[0])) == 16
        if x & (x-1) == 0:
            print("sites",len(lower[0]),"index",64*x+23,"counts",lower[1],upper[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--distance", action="store_true", help="test all root-preserving relabelings")
    parser.add_argument("--exponent", type=int, help="emit both labeled boards at x=2^k")
    args = parser.parse_args()
    check()
    if args.distance:
        print("rooted permutations at distances zero through eight", rooted_distance())
    if args.exponent is not None:
        if args.exponent < 1:
            parser.error("the exponent must be positive")
        x = 1 << args.exponent
        for name, core in [("lower",LOW), ("septuple",relabel_high())]:
            board, h = build(core,x,2*x)
            print(name, "height", h, "outgoing rows", board)
