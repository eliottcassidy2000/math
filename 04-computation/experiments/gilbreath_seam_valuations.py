"""Verify the truncated translation and constant progressions on basis vectors."""

from math import comb


def lucas(x, j):
    return int(j >= 0 and x & j == j)


def exact(x, j):
    if j < 0:
        return 0
    return (comb(x, j) if x >= 0 else (-1) ** j * comb(j - x - 1, j)) % 2


def direct(x, y, order, cut):
    # Subtract the Newton interpolant of the first cut+1 samples.
    row = [exact(j + y, order) for j in range(cut + 1)]
    ans = exact(x + y, order)
    for j in range(cut + 1):
        ans ^= row[0] * exact(x, j)
        row = [a ^ b for a, b in zip(row, row[1:])]
    return ans


def blocked(x, y, order, cut, width):
    hi, lo = divmod(x, width)
    first, last = divmod(cut, width)
    ans = 0
    for block in range(first, order // width + 1):
        start = block * width
        full = lucas(hi, block) * lucas(lo + y, order - start)
        assert full == sum(lucas(x, start + r) * lucas(y, order - start - r)
                           for r in range(width)) % 2
        ans ^= full
        if block == first:
            ans ^= sum(lucas(x, start + r) * lucas(y, order - start - r)
                       for r in range(last + 1)) % 2
    return ans


def check():
    tests = restrictions = 0
    hostile = 0
    for y in range(9):
        for cut in range(9):
            for order in range(cut + 1, 19):
                values = {x: direct(x, y, order, cut) for x in range(-16, 16)}
                assert not any(values[x] for x in range(cut + 1))
                for width in (2, 4, 8, 16):
                    for x, value in values.items():
                        assert value == blocked(x, y, order, cut, width)
                        tests += 1
                    v = cut % width
                    for step in (1, 2, 4, 8):
                        if step > width:
                            continue
                        for period in (1, 2, 4, 8, 16):
                            if not step <= period <= width:
                                continue
                            groups = {}
                            for x, value in values.items():
                                hi, lo = divmod(x, width)
                                if (x + y) % period or (lo > v and period <= v):
                                    continue
                                key = (hi, (lo + y) // width)
                                groups.setdefault(key, []).append(value)
                            for group in groups.values():
                                if len(group) < 2:
                                    continue
                                if order % step or order % width == 0:
                                    assert len(set(group)) == 1
                                    restrictions += 1
                                elif len(set(group)) > 1:
                                    hostile += 1
    assert hostile > 0
    print("translations", tests, "progressions", restrictions,
          "in-band changes", hostile)


if __name__ == "__main__":
    check()
