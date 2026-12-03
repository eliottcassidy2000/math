"""Ascending five-tetrahedral diagrams, conditional only on the cited finite four-term seed."""
from bisect import bisect_left, bisect_right
from itertools import combinations_with_replacement
from math import comb


LOW = 343_868
HIGH = 256_000_000_000
LAST_BRIDGE = 715_539
OFFSET_CAP = 293_827


def tetra(i):
    return comb(i+2, 3)


def denominations(limit):
    values = [0]
    while values[-1] <= limit:
        values.append(tetra(len(values)))
    return values


def prefix(stop):
    mask = (1 << (stop+1))-1
    coins = denominations(stop)[:-1]
    reach = 1
    for terms in range(1, 5):
        expanded = 0
        for value in coins:
            expanded |= reach << value
        reach = expanded & mask
        if terms == 3:
            three = reach.to_bytes((stop+8)//8, 'little')
    four = reach.to_bytes((stop+8)//8, 'little')

    def contains(bits, value):
        return value >= 0 and (bits[value//8] >> (value%8)) & 1

    assert [n for n in range(148_437, LOW) if not contains(four, n)] == [148_437, 343_867]

    def run(colors):
        possible = {1}
        for n in range(2, stop+1):
            possible = {y for y in colors if
                        any(contains(four, n-x) if x == y else contains(three, n-x-y)
                            for x in possible)}
            if not possible:
                return n, possible
        return None, possible

    assert run((1, 4))[0] == 108
    assert run((1, 4, 10))[0] == 444
    failure, possible = run((1, 4, 10, 20))
    assert failure is None and 1 in possible
    print('A prefix from 1 to', stop, 'can end with shared row 1.')


def greedy_limit(bound, coins):
    j = bisect_right(coins, bound)-1
    return max(bound-coins[j], coins[j]-coins[j-1]-1)


def corrections(limit, coins):
    small = coins[:bisect_right(coins, OFFSET_CAP)]
    three = bytearray(OFFSET_CAP+1)
    for x, y, z in combinations_with_replacement(small, 3):
        if x+y+z <= OFFSET_CAP:
            three[x+y+z] = 1
    offsets = []
    for r in range(limit+1):
        start = bisect_left(coins, r)
        end = bisect_right(coins, r+OFFSET_CAP)
        value = next((coins[i]-r for i in range(start, end) if three[coins[i]-r]), None)
        assert value is not None, r
        offsets.append(value)
    assert (max(offsets), offsets.index(max(offsets))) == (293_827, 268_648)
    return offsets


def check_shells():
    coins = denominations(HIGH)
    limit = greedy_limit(greedy_limit(HIGH, coins), coins)
    assert limit == 270_479
    offsets = corrections(limit, coins)
    t = tetra(127)
    stop = LOW+2
    old_height = stop
    max_offset = 0
    for a in range(1, LAST_BRIDGE+1):
        gap = comb(a+2, 2)
        residual = gap-1
        for _ in range(2):
            residual -= coins[bisect_right(coins, residual)-1]
        b = offsets[residual]
        new_height = tetra(a+1)+t+b-1
        assert old_height+2 <= new_height
        assert LOW <= old_height+1-tetra(a) <= HIGH
        assert LOW <= new_height-tetra(a) <= HIGH
        assert LOW <= t+b <= HIGH
        old_height = new_height
        max_offset = max(max_offset, b)
    assert (max_offset, old_height) == (171_408, 61_059_370_189_246_080)
    a = LAST_BRIDGE+1
    gap = comb(a+2, 2)
    residual = gap-1
    for _ in range(2):
        residual -= coins[bisect_right(coins, residual)-1]
    new_right = tetra(100) + offsets[residual]
    assert new_right == 177_126 and gap+new_right-1 <= HIGH
    assert old_height+2 < tetra(a+1)+new_right-1
    pivot = tetra(27)
    before = [62_196, 62_196, 215_820]
    at = [255_335_176_404, 285_129_390, 379_853_530]
    after = [364, 22_100, 317_750]
    assert all(x in coins for x in before+at+after)
    assert pivot+sum(before) == 343_866
    assert pivot+sum(at) == gap+343_867
    assert pivot+sum(after) == 343_868
    terminal = tetra(a+1)+HIGH
    assert terminal == 61_059_882_188_714_091
    # From any input diagram of 10^6 hold its least positive row, then use
    # the three-row meeting diagram to enter shell 2000.
    assert 1_000_000 not in coins
    assert 1_000_000-500_000 >= LOW
    assert tetra(156) > t+OFFSET_CAP
    assert tetra(156)+500_000 < comb(2002, 2)
    assert tetra(2000)+tetra(156) <= HIGH
    print('Correction table ends at', limit, 'and maximum scheduled offset is', max_offset)
    print('Final anchor', a+1, 'and terminal height', terminal)


if __name__ == '__main__':
    prefix(LOW+2)
    check_shells()
