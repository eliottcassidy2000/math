"""Exact rooted return-shadow switch examples and finite coefficient-bank census."""

import argparse
import sys
from collections import defaultdict
from math import isqrt, prod
from pathlib import Path

PACKETS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PACKETS / "chanpak_absolute_entropy_27_31_33"),
                str(PACKETS / "fermat_signed_collatz_triangle_probe_20261202")]
import returns_check as shadow
import tail_targets as tail


def signed_order_code(rows):
    """Five in-neighbor bits in transitive order after switching at the mark."""
    signs = [row & 1 for row in rows]
    degrees = [sum((row >> j & 1) ^ signs[i] ^ signs[j] for j in range(6) if i != j)
               for i, row in enumerate(rows)]
    assert degrees[0] == 5 and sorted(degrees) == list(range(6))
    return sum(1 << (4 - degree) for degree, sign in zip(degrees, signs) if sign)


def rooted_shadows():
    q = 65537
    multiplier = (3**7 * pow(2048, -1, q)) % q
    representatives = {}
    for u in range(1, (q+1)//2):
        rows = shadow.board([u*pow(multiplier, j, q) % q for j in range(6)], q)
        code = signed_order_code(rows)
        if code not in representatives:
            start = shadow.positive_start(17, 55, q, u)
            assert shadow.sample(start, 7, 6, q) == rows
            board = tail.reindex(rows, (1, 2, 3, 4, 5, 0))
            seed = tail.signature(board, tail.profiles(board)[5])
            representatives[code] = u, board, seed, tail.strong(board)
        if len(representatives) == 32:
            break
    assert len(representatives) == 32 and u == 130
    states = [entry[2] for entry in representatives.values()]
    assert len(set(states)) == 32 and sum(s.starts > 0 for s in states) == 27
    return representatives


# For each entry, the given base has order n-1 modulo n.
# Prime factors under a million are certified by trial division.
ORDER_CERTIFICATES = {
    18478843: (11, [2, 3, 1213, 2539]),
    1397023: (17, [2, 3, 11, 61, 347]),
    3277415959: (3, [2, 3, 17, 23, 1397023]),
    242251419808221749: (2, [2, 2, 18478843, 3277415959]),
    21997681: (7, [2, 2, 2, 2, 3, 5, 151, 607]),
    114783899459: (2, [2, 2609, 21997681]),
    107667297692543: (5, [2, 7, 67, 114783899459]),
    242251419808221751: (3, [2, 3, 3, 5, 5, 5, 107667297692543]),
    6654474143: (5, [2, 30391, 109481]),
    40375236634703627: (2, [2, 31, 97861, 6654474143]),
    242251419808221763: (2, [2, 3, 40375236634703627]),
}


def certify_prime(n):
    if n < 1_000_000 or n == 225665981:
        assert n >= 2 and all(n % i for i in range(2, isqrt(n)+1))
        return
    base, factors = ORDER_CERTIFICATES[n]
    assert prod(factors) == n-1 and pow(base, n-1, n) == 1
    for q in set(factors):
        certify_prime(q)
        assert pow(base, (n-1)//q, n) != 1


def explicit_examples(seeds):
    u, board, seed, _ = seeds[5]
    assert u == 1 and shadow.positive_start(17, 55, 65537, u) == (1 << 64)-17
    assert seed == tail.Seed(41, 49, 7, 9, 84, 56, 5)
    cores = [
        tail.Kernel((38, 60, 56, 17, 33, 8), (38, 60, 40, 17, 37, 8), 5, 25, 28, 10, 2),
        tail.Kernel((38, 60, 24, 49, 33, 4), (38, 52, 24, 51, 33, 4), 5, 29, 31, 11, 2),
    ]
    for kernel in cores:
        up = tail.profiles(kernel.upper)[kernel.root]
        low = tail.profiles(kernel.lower)[kernel.root]
        assert up[:2] == low[:2] == (kernel.h, kernel.response)
        assert (up[2], low[2]) == (kernel.endpoint-kernel.diff, kernel.endpoint)
        assert tail.strong(kernel.upper) and tail.strong(kernel.lower)
        assert tail.endpoint_factor(kernel) in ((15, 1), (23, 1))
    first, infinite = [seed.transfer(k) for k in cores]
    for word, target in ((161, 624049), (1108, 7*624049)):
        assert first.height(word, tail.inversions(word)) == target
        assert word in tail.invert(first, target)
    assert infinite == tail.Transfer(2631, 4228, 261, 116, 14)
    assert [tail.inversions(t) for t in (408, 2862)] == [368, 1558]
    for n in (*range(1, 65), 128, 1024):
        N = (28201777 << n) + 51765
        for word, target in (((6544 << n)-11, N), ((45808 << n)-11, 7*N)):
            assert infinite.height(word, tail.inversions(word)) == target
    for n in (624049, 225665981):
        certify_prime(n)
    p = (28201777 << 33) + 51765
    for n in (p, p+2, p+14):
        certify_prime(n)
    print("literal shadow start", (1 << 64)-17, "rooted states", len(seeds))
    print("four certified endpoints", p+14, p, 7*(p+2), 7*p)


def literal_right_profiles(seeds):
    """Independent subset DP on both actual right inputs of the smaller pair."""
    _, board, seed, _ = seeds[5]
    for word, target in ((161, 624049), (1108, 7*624049)):
        rows = tail.extend(board, word)
        h, r, s, _ = tail.right_state(rows, 5)
        assert s == seed.starts and tail.strong(rows)
        assert (25*h + 28*r - 8*s, 25*h + 28*r - 10*s) == (target+14, target)
        print("literal right side", word, h, r, s)


def prime_sieve(limit):
    primes = bytearray([1])*(limit+1)
    primes[:2] = bytes(2)
    for d in range(2, isqrt(limit)+1):
        if primes[d]:
            primes[d*d::d] = bytes((limit-d*d)//d + 1)
    for excluded in (2, 3, 7):
        if excluded <= limit:
            primes[excluded] = 0
    return primes


def prime_pairs(heights, gap, primes, upper):
    # heights are always LANDINGS. The cap applies to the selected endpoints.
    shift = gap if upper else 0
    return {h+shift for h in heights if h+shift < len(primes)
            and primes[h+shift] and 7*(h+shift)-shift in heights}


def census(seeds, cores, bound, bare):
    primes = prime_sieve(bound//7)
    # Columns: common rooted shadow, common rooted shadow and kernel.
    counts = [[set(), set()] for _ in range(2)]
    fermat_hits = set()
    for _, board, seed, connected in seeds.values():
        if not seed.starts:
            continue
        by_gap = defaultdict(set)
        for k in cores:
            transfer = seed.transfer(k)
            stop = 1 if bare else (bound-transfer.base)//transfer.linear + 1
            heights = set()
            for word in range(int(not connected), stop):
                h = transfer.height(word, tail.inversions(word))
                if h <= bound:
                    heights.add(h)
            for upper in (0, 1):
                counts[upper][1].update(prime_pairs(heights, transfer.gap, primes, upper))
            by_gap[transfer.gap].update(heights)
        for gap, heights in by_gap.items():
            for upper in (0, 1):
                counts[upper][0].update(prime_pairs(heights, gap, primes, upper))
            fermat_hits.update(heights & {65537, 7*65537})
    return counts, fermat_hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=int, metavar="BOUND",
                        help="enumerate the marked and unrestricted kernels through order seven")
    parser.add_argument("--literal", action="store_true", help="subset-DP checks on the enlarged right inputs of orders 14 and 17")
    flags = parser.parse_args()
    seeds = rooted_shadows()
    explicit_examples(seeds)
    if flags.literal:
        literal_right_profiles(seeds)
    if flags.census is None:
        return
    if flags.census < 49:
        parser.error("--census expects a bound of at least 49")
    for physical in (False, True):
        cores = list(tail.kernels(7, physical))
        largest_bare = max(state.base+state.gap for _, _, seed, connected in seeds.values()
                           if connected and seed.starts for k in cores for state in (seed.transfer(k),))
        assert largest_bare == 25575
        for bare in (True, False):
            counts, hits = census(seeds, cores, flags.census, bare)
            print("kernels", len(cores), "bare", bare,
                  "landing and starting counts", [[len(x) for x in row] for row in counts],
                  "Fermat landings", sorted(hits))
            if flags.census == 10_000_000:
                sizes = [[len(x) for x in row] for row in counts]
                assert sizes == ([[0, 0], [0, 0]] if bare else [[63, 6], [230, 16]])
                assert not hits
            if flags.census == 10_000_000 and physical and not bare:
                assert counts[0][1] == {446767, 506731, 624049, 780037, 981067, 1407547}
                assert len(counts[0][0]) == 63
                print("same physical kernel landing primes", sorted(counts[0][1]))


if __name__ == "__main__":
    main()
