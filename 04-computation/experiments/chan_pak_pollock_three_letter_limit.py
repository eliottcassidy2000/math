"""Finite checks for the fourth mixed difference and the signed trit decoder."""

from itertools import combinations, product

from chan_pak_six_carry_interval import address, digit, value
from chan_pak_splice_direct_dp import board, paths
from chan_pak_two_apex_23_61 import transfer


def mixed(word, sites, masks, terminal=()):
    total = 0
    for bits in product((0, 1), repeat=4):
        w = list(word)
        for i, mask, bit in zip(sites, masks, bits):
            w[i] = w[i] & ~mask | bit*mask
        count = paths(board(w, terminal)) if terminal else transfer(w)[0]
        total += (-1)**sum(bits) * count
    return total


def differences():
    frames = 0
    for n in range(7, 12):
        for sites in combinations(range(n), 4):
            i, j, k, l = sites
            if min(j-i, k-j, l-k) < 2:
                continue
            x = 2**(j-i+l-k-2)
            for masks, expected in (((2, 2, 1, 1), x),
                                    ((2, 1, 1, 2), 2*x*(1+3**(k-j-1)))):
                for b in range(4):
                    word = tuple((b+i) % 4 for i in range(n))
                    assert mixed(word, sites, masks) == expected
                    frames += 1
                    if n == 7:
                        assert mixed(word, sites, masks, (2, 4, 1)) == 3*expected
    print("Bare quartic coefficients checked", frames)
    print("Directed-triangle terminal by adjacency DP", 8)


def residuals():
    for n in range(1, 11):
        prefixes = [set() for _ in range(n+1)]
        for x in range(3**n):
            w = address(x, n)
            assert value(w) == x
            y = x
            for j in range(n, 0, -1):
                assert digit(w[j-1]) >= 0
                y, r = divmod(y - 2**(j-1)*digit(w[j-1]), 3)
                assert not r
                if y < 0:
                    k = j-1
                    assert 1-2**k <= y and w[:k] == address(y, k)
                    prefixes[k].add(w[:k])
                    break
        assert all(len(p) < 2**k for k, p in enumerate(prefixes))
    print("First negative residual decomposition through width ten")


if __name__ == "__main__":
    assert [transfer(w)[0] for w in ((1, 0, 2, 1), (1, 1, 2, 1))] == [23, 25]
    differences()
    residuals()
