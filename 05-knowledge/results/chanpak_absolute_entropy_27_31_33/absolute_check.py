"""Invert absolute heights in the pair of synchronized six-site switch families."""

import argparse
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "chanpak_marked_product_switch_20261202"))
from one_arc_check import profiles, right_state


SEEDS = (
    ((29, 31, 11, 13),
     ((16, 25, 3, 5, 44, 15), 5), ((16, 65, 11, 35, 14, 87, 157, 63), 7)),
    ((37, 38, 10, 11),
     ((10, 12, 33, 20, 39, 11), 4), ((16, 25, 67, 133, 44, 15, 59, 119), 7)),
)
KERNEL = (2, 28, 57, 49, 33, 3)


def step(state, bit):
    h, r, s, d = state
    return 23*h+24*r-(8+2*bit)*s, 296*r-(75+12*bit)*d, d, 23*d


def evaluate(seed, bits):
    for bit in bits:
        seed = step(seed, int(bit))
    return seed[0]


def losses(seed, k):
    _, _, s, d = seed
    result = []
    for j in range(1, k+1):
        t = k-j
        result.append(2*23**t*s + 288*d*((296**t-23**t)//273))
        s, d = d, 23*d
    return result


def decode(loss, deficit):
    if len(loss) < 2:
        if not deficit:
            return "0"*len(loss)
        return "1" if len(loss) == 1 and deficit == loss[0] else None
    bits = []
    for j, cost in enumerate(loss[:-2], 1):
        modulus = 23**j
        if deficit % modulus == 0:
            bits.append("0")
        elif (deficit-cost) % modulus == 0:
            bits.append("1")
            deficit -= cost
        else:
            return None
    modulus = 23**(len(loss)-1)
    for x, y in product((0, 1), repeat=2):
        cost = x*loss[-2]+y*loss[-1]
        if (deficit-cost) % modulus == 0:
            return "".join(bits) + f"{x}{y}" if deficit == cost else None
    return None


def addresses(target):
    """Return every ordinary (seed, word) address for the prescribed integer."""
    found = []
    for seed, _, _ in SEEDS:
        small = large = seed
        k = 0
        while small[0] <= target:
            if target <= large[0]:
                bits = decode(losses(seed, k), large[0]-target)
                if bits is not None:
                    found.append((seed[0], bits))
            small = step(small, 1)
            large = step(large, 0)
            k += 1
    return found


def attach(A, a, B, b):
    n = len(A)
    tail = ((1 << len(B))-1) << n
    rows = [row | tail for row in A] + [row << n for row in B]
    rows[a] ^= 1 << (n+b)
    rows[n+b] ^= 1 << a
    return tuple(rows), n+b


def prime_by_trial(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def verify_prime(n, factors):
    """Full factorization of n-1 and a Lucas witness of order n-1."""
    assert prod(p**e for p, e in factors) == n-1
    assert all(prime_by_trial(p) for p, _ in factors)
    assert pow(2, n-1, n) == 1
    assert all(gcd(pow(2, (n-1)//p, n)-1, n) == 1 for p, _ in factors)


def verify():
    flipped = list(KERNEL)
    flipped[1] ^= 1 << 4
    flipped[4] ^= 1 << 1
    for i, kernel in enumerate((KERNEL, tuple(flipped))):
        assert profiles(kernel)[0][:6] == (23, 24, 8+2*i, 296, 75+12*i, 1)
        for seed, lower, upper in SEEDS:
            for factor, (rows, b) in ((1, lower), (7, upper)):
                state = tuple(factor*x for x in seed)
                assert right_state(rows, b) == state
                joined, root = attach(kernel, 0, rows, b)
                assert right_state(joined, root) == step(state, i)
    checks = 0
    for seed, _, _ in SEEDS:
        for k in range(13):
            cost = losses(seed, k)
            base = evaluate(seed, "0"*k)
            assert all(23*a > 296*b for a, b in zip(cost, cost[1:]))
            residues = set()
            for bits in product("01", repeat=k):
                word = "".join(bits)
                target = evaluate(seed, word)
                assert target == base - sum(int(b)*d for b, d in zip(bits, cost))
                assert decode(cost, base-target) == word
                assert (seed[0], word) in addresses(target)
                if k >= 2:
                    residues.add(target % 23**(k-1))
                checks += 1
            if k >= 2:
                assert len(residues) == 2**k
    print("literal one-layer state checks: 8; absolute inverses:", checks)
    certificates = {
        470829442891215011: ((2, 1), (5, 1), (3389, 1), (162079, 1), (85716671, 1)),
        470773752382855213: ((2, 2), (3, 1), (43, 1), (83, 1), (787, 1), (13967211667, 1)),
        181192955253085619603: ((2, 1), (11, 1), (2381, 1), (2665843, 1), (1297551677, 1)),
        25859062905277762267: ((2, 1), (3, 1), (443, 1), (10072037, 1), (965918521, 1)),
    }
    for n, factors in certificates.items():
        verify_prime(n, factors)
    for target, expected in [
        (288773, (37, "00")), (288751, (37, "01")),
        (470829442891215011, (29, "1001110")),
        (470773752382855213, (29, "1011110")),
        (181192955253085619603, (37, "00111000")),
        (7*25859062905277762267, (37, "01111000")),
    ]:
        assert addresses(target) == [expected]
        print(target, expected, "sevenfold", 7*target)
    assert all(prime_by_trial(p) for p in (288773, 288751, 34359738421))
    assert not any(prime_by_trial(n) for n in range(2**35+1, 34359738421))
    assert not addresses(34359738421)
    print("first prime above 2^35: no address")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=int, nargs="?")
    args = parser.parse_args()
    if args.target is None:
        verify()
    else:
        print("ordinary", addresses(args.target))
        print("sevenfold", addresses(args.target//7) if args.target % 7 == 0 else [])
