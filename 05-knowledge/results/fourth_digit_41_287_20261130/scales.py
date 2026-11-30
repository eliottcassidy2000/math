"""Check every two-mark response and the sixteen prime/sevenfold certificates."""
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from core_witnesses import synchronize
from children import gap_set, height, require

NORMAL = {1: (12, 13), 9: (7, 12), 11: (7, 11), 13: (6, 10)}
PRIME_ADDRESSES = (
    (13,30), (13,34), (1,33), (9,30), (13,32), (1,33), (11,29), (1,33),
    (1,37), (9,38), (11,29), (9,31), (13,32), (11,33), (9,29), (9,33),
)


def rows(n, word):
    result = [0]*n
    pairs = list(combinations(range(n), 2))
    require(len(word) == len(pairs) and not set(word)-set("01"), "tournament word")
    for (i, j), bit in zip(pairs, word):
        u, v = (i, j) if bit == "1" else (j, i)
        result[u] |= 1 << v
    return tuple(result)


def main():
    bank = {}
    for line in Path(__file__).with_name("four_scales.txt").read_text().splitlines():
        if line.startswith("#"):
            continue
        *values, word = line.split()
        odd, a, m, n, s, i, j = map(int, values)
        core = rows(n, word)
        require(0 <= i < j < n, "two distinct marked vertices")
        won = (1 << i) | (1 << j)
        for k in (1, 2):
            measured = height(gap_set(core, won, k))
            require(measured == m*(a + (odd << (s+k))), "affine coefficients")
        exponent, order = NORMAL[odd]
        require(n + exponent - s <= order and s <= exponent, "padding")
        pad = synchronize(core, (i,j), exponent-s, order)
        require(pad[0] & 2 and len(pad) == order, "fixed two-head orientation")
        key = (odd, a, m)
        require(key not in bank, "unique certificate")
        bank[key] = n, s
    require(set(bank) == set(product(NORMAL, range(25,56,2), (1,7))), "full bank")
    for a, (odd, e) in zip(range(25,56,2), PRIME_ADDRESSES):
        p = a + (odd << e)
        require(p > 4294969295 and p % 2 and
                all(p % f for f in range(3, isqrt(p)+1, 2)), "prime certificate")
        require(p % 32 == a % 32, "residue")
        orders = []
        for m in (1, 7):
            n, s = bank[odd, a, m]
            require(e-s >= 1, "positive spacer count")
            orders.append(n + e - s + 1)
        print(a, odd, e, p, 7*p, *orders)


if __name__ == "__main__":
    main()
