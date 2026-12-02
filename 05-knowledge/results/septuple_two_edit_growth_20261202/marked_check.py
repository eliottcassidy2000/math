"""Check strong one-arc pairs at N and 7N under arbitrary tournament substitution."""
import argparse
from dataclasses import dataclass
from math import gcd, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_absolute_entropy_27_31_33"))
from tail_targets import inversions, path_counts, profiles, reindex, signature, strong, tournament


def flip(rows, i, j):
    result = list(rows)
    result[i] ^= 1 << j
    result[j] ^= 1 << i
    return tuple(result)


def ordinal(left, right):
    m = len(left)
    right_mask = ((1 << len(right)) - 1) << m
    return tuple(row | right_mask for row in left) + tuple(row << m for row in right)


def guarded(seed, payload):
    joined = ordinal(ordinal(seed, payload), (0,))
    return flip(joined, len(seed) - 1, len(joined) - 1)


@dataclass(frozen=True)
class Host:
    upper: tuple
    arc: tuple
    root: int
    seed: tuple
    donor_signature: tuple
    left_sites: tuple
    left_root: int

    def built(self, receiver):
        for donor in (self.upper, flip(self.upper, *self.arc)):
            yield flip(ordinal(donor, receiver), self.root, len(donor) + len(self.seed) - 1)


FIRST = (
    Host((118, 124, 120, 17, 96, 72, 8), (3, 4), 6,
         (246, 76, 184, 241, 226, 194, 132, 2), (33, 34, 16, 2), (0, 1, 2, 3), 1),
    Host((234, 188, 121, 240, 225, 192, 130, 4), (6, 7), 5,
         (86, 252, 216, 241, 224, 69, 128, 33), (287, 385, 71, 2), (0, 1, 2, 4), 2),
)
SECOND = (
    Host((38, 60, 24, 49, 33, 4), (1, 3), 5,
         (242, 124, 105, 113, 100, 192, 0, 94), (29, 31, 11, 2), (0, 1, 2, 4), 1),
    Host((234, 220, 185, 240, 97, 66, 132, 48), (4, 5), 7,
         (54, 124, 104, 49, 4, 16, 57), (371, 456, 84, 2), (0, 1, 2, 4), 2),
)
CHARTS = (
    (FIRST, (37931, 43031, 14)),
    (SECOND, (7143, 22118, 20)),
)
FACTOR_TWO = (2, 4, 9, 3)
FACTOR_SEVEN = (2, 12, 17, 53, 3, 23)
EMBEDDINGS = (
    ((2, 3, 0, 1), (9, 14, 8, 6, 13, 7)),
    ((4, 0, 1, 2), (13, 8, 12, 9, 15, 11)),
)


def payload_counts(payload):
    heights, _ = path_counts(payload)
    full = (1 << len(payload)) - 1
    return heights[full], sum(h * heights[full ^ m] for m, h in enumerate(heights))


def seed_check(host):
    donor = host.upper
    lower = flip(donor, *host.arc)
    a, b, e, delta = host.donor_signature
    for rows, end in ((donor, e - delta), (lower, e)):
        assert strong(rows) and profiles(rows)[host.root][:3] == (a, b, end)
        s = reindex(rows, host.left_sites)
        assert profiles(s)[host.left_sites.index(host.left_root)][5] == delta
    assert not set(host.arc).issubset(host.left_sites)
    seed = signature(host.seed, profiles(host.seed)[-1])
    p = a * seed.height + b * seed.response - e * seed.starts
    q = a * (seed.start_covers + seed.deleted_height) + b * seed.two_paths
    return p, q, delta * seed.starts


def test_payload(host, payload, want, literal=False):
    receiver = guarded(host.seed, payload)
    h, z = payload_counts(payload)
    p, q, gap = want
    seed = signature(host.seed, profiles(host.seed)[-1])
    actual = profiles(receiver)[len(host.seed) - 1]
    assert actual[0] == seed.height * h + (seed.start_covers + seed.deleted_height) * z
    assert actual[4] == seed.response * h + seed.two_paths * z
    assert actual[5] == seed.starts * h and strong(receiver)
    a, b, e, delta = host.donor_signature
    target = p * h + q * z
    assert a * actual[0] + b * actual[4] - e * actual[5] == target
    assert delta * actual[5] == gap * h
    upper, lower = host.built(receiver)
    assert flip(upper, *host.arc) == lower and strong(upper) and strong(lower)
    if literal:
        assert [path_counts(board)[0][-1] for board in (upper, lower)] == [target + gap*h, target]
    if host in FIRST:
        left, right = EMBEDDINGS[FIRST.index(host)]
        start = len(host.upper) + len(host.seed)
        psites = tuple(range(start, start + len(payload)))
        assert set(left).isdisjoint(right + psites)
        for board in (upper, lower):
            assert reindex(board, left) == FACTOR_TWO
            assert reindex(board, right + psites) == ordinal(FACTOR_SEVEN, payload)


def isprime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def prime_examples():
    inputs = (
        (0, ((38, 60, 24, 49, 33, 4),), 14869919),
        (1, ((0,), (0,), (0,)), 184087),
        (1, ((2, 12, 9, 1), (78, 28, 120, 112, 33, 67, 18), (0,)), 2309268751),
    )
    for index, blocks, prime in inputs:
        _, (p, q, gap) = CHARTS[index]
        payload = ()
        h = z = 1
        for block in blocks:
            payload = ordinal(payload, block)
            block_h, block_z = payload_counts(block)
            h *= block_h
            z *= block_z
        assert payload_counts(payload) == (h, z)
        assert p * h + q * z == prime and isprime(prime)
        assert gcd(h, z) == 1 and 2**len(payload) <= z and (1+len(payload))*h <= z
        if index == 0:
            assert len(payload) % 2 == 0 and (prime + gap*h) % 3 == 0
            assert (7*prime + gap*h) % 3 == 0
        if prime == 2309268751:
            assert (h, z, gap*h) == (665, 104192, 13300)
            assert isprime(prime + gap*h) and isprime(prime + gap*h//7)
        print(f"p={prime} on payload order {len(payload)}, common loss {gap*h}, septuple {7*prime}")


def tail_bank():
    """Decide constant-block Fermat families in the existing TAIL coefficient bank."""
    lines = iter(sys.stdin)
    num_kernels, num_seeds = map(int, next(lines).split())
    assert num_kernels in (23, 26) and num_seeds == 52570
    kernels = [tuple(map(int, next(lines).split())) for _ in range(num_kernels)]
    totals = {1: 0, 7: 0}
    hits = {1: 0, 7: 0}
    for _ in range(num_seeds):
        height, response, starts, h, z, a_sum, ending, _strong = map(int, next(lines).split())
        for a, b, e, _delta in kernels:
            base = a*height + b*response - e*starts
            beta, alpha, gamma = a*a_sum + b*z, a*h, a*(h-ending)
            assert alpha % 2 and beta > 7
            for slope, intercept, ones in (
                (beta + alpha, base, False), (beta, base - beta + gamma, True)
            ):
                slope_odd = slope // (slope & -slope)
                for q in (1, 7):
                    if q % slope_odd:
                        continue
                    prefix = q // slope_odd
                    correction = inversions(prefix-1) if ones else inversions(prefix)-prefix+1
                    totals[q] += 1
                    hits[q] += intercept + alpha*correction == q
    assert not any(line.strip() for line in lines)
    assert totals == ({1: 27, 7: 71} if num_kernels == 26 else {1: 25, 7: 68})
    assert hits == {1: 0, 7: 0}
    print(f"{num_kernels} kernels, {num_seeds} seeds; slope-compatible counts {totals}, hits {hits}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--literal", action="store_true",
                        help="also count all eight full singleton-payload hosts by subset DP")
    parser.add_argument("--tail-bank", action="store_true",
                        help="read the emitted TAIL bank on stdin and test the exact Fermat conditions")
    args = parser.parse_args()
    if args.tail_bank:
        tail_bank()
        return
    assert tuple(row[5] for row in profiles((2, 12, 9, 1))) == (1, 1, 2, 1)
    assert profiles(FACTOR_TWO)[-1][5] == 2 and profiles(FACTOR_SEVEN)[-1][5] == 7
    for hosts, (p, q, gap) in CHARTS:
        assert gcd(p, 2*q) == 1
        for m, host in zip((1, 7), hosts):
            want = m*p, m*q, gap
            assert seed_check(host) == want
            for n in range(1, 4):
                for mask in range(1 << (n*(n-1)//2)):
                    test_payload(host, tournament(n, mask), want, args.literal and n == 1)
    for n in range(1, 6):
        for mask in range(1 << (n*(n-1)//2)):
            h, z = payload_counts(tournament(n, mask))
            assert (z - (-1)**n * h) % 3 == 0
    prime_examples()
    print("Both coefficient pairs, four marked kernels, shared induced types and 44 guarded payloads verified.")


if __name__ == "__main__":
    main()
