"""Exact local identities used in GILBREATH-VISIBLE-MASKS.md."""
from math import comb


def clipped(j, left):
    conflict = j & left
    if conflict:
        h = 1 << (conflict.bit_length() - 1)
        p = j % h
        first = p + (left % h) + 1
    else:
        p = first = 0
    visible = (j ^ p) & ((1 << left.bit_length()) - 1)
    return p, first, visible


def mask_checks(limit):
    seen = overlaps = ranks = 0
    for j in range(1, limit + 1):
        for left in range(limit + 1):
            p, first, visible = clipped(j, left)
            seen += 1
            overlaps += bool(j & left)
            earliest = None
            for i in range(j + left + 1):
                ranks += 1
                actual = comb(j + left - i, j) & 1
                if actual and earliest is None:
                    earliest = i
                bits = i - left - 1
                prediction = (first <= i <= left and
                              bits & p == p and bits & visible == visible)
                assert actual == prediction
            assert earliest == first
    print(seen, overlaps, ranks)


def wall_checks(limit):
    # Least significant bit is the leftmost entry. Wall zeros may end
    # at n itself or may be followed by a wall one at n.
    cases = 0
    for n in range(1, limit + 1):
        for word in range(1, 1 << (n + 1), 2):
            rows = [word]
            for _ in range(n):
                rows.append(rows[-1] ^ (rows[-1] >> 1))
            s = max(j for j in range(n) if rows[j] & 1)
            for j in range(s + 1, n + 1):
                skipped = (rows[j - 1] >> (n - j)) & 1
                assert skipped == (j == s + 1)
            cases += 1
    print(cases)


if __name__ == "__main__":
    mask_checks(127)
    wall_checks(14)
