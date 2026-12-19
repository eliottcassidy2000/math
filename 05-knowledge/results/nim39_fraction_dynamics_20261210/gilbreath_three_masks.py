"""Independent checks for GILBREATH-THREE-MASKS.md.

Run python3 -B gilbreath_three_masks.py. At width 2^k test every disjoint
pair of required-bit lists, relative phase, and 0/1 change in each phase.
One phase can be fixed at zero since every cyclic interval is tested.
"""
from itertools import accumulate, product


def check(k):
    size = 1 << k
    rules = [[sum(1 << i for i in range(size) if (i - c) & m == m)
              for c in range(size)] for m in range(size)]
    seen = largest = 0
    for a, b in product(range(size), repeat=2):
        if a & b:
            continue
        s = (a | b).bit_count()
        for c in range(size):
            before = rules[a][0] & rules[b][c]
            if before.bit_count() != size >> s:
                raise ArithmeticError("independence", k, a, b, c)
            for x, y in ((1, 0), (0, 1), (1, 1)):
                after = rules[a][x] & rules[b][(c + y) % size]
                if after.bit_count() != before.bit_count():
                    raise ArithmeticError("complete periods", k, a, b, c, x, y)
                # Empty changes do not affect any partial count.
                # A zero-total word's maximum absolute interval sum
                # equals the range of its partial sums, including wraps.
                changes = before ^ after
                if changes:
                    steps = (1 if after & (1 << j) else -1 for j in range(size)
                             if changes & (1 << j))
                    prefix = list(accumulate(steps, initial=0))
                    width = max(prefix) - min(prefix)
                    if width > 1:
                        raise ArithmeticError("partial discrepancy", k, a, b, c,
                                              x, y, width, s)
                    largest = max(largest, width)
                seen += 1
    # Coincident bit at opposite phases. No joint successes.
    h = size >> 1
    if rules[h][0] & rules[h][h]:
        raise ArithmeticError("opposite phases", k)
    print(f"k={k} disjoint cases={seen} largest interval change={largest}")


if __name__ == "__main__":
    for bits in range(1, 8):
        check(bits)
