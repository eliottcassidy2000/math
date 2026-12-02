"""Construct a one-arc drop onto a prescribed height at a prescribed positive gap."""
import argparse
import subprocess
import sys
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_marked_product_switch_20261202"))
from one_arc_check import path_counts, profiles, right_state, tournament
from product_switch import strong


@dataclass(frozen=True)
class Transfer:
    base: int
    linear: int
    inversion: int
    odd: int
    gap: int

    def height(self, word, f):
        return self.base + self.linear * word + self.inversion * f + self.odd * (word & 1)


@dataclass(frozen=True)
class Kernel:
    upper: tuple
    lower: tuple
    root: int
    h: int
    response: int
    endpoint: int
    diff: int


def six():
    return Kernel(tournament(6, 286), tournament(6, 414), 0, 23, 24, 10, 2)


def representatives(n, connected=False):
    command = ["gentourng", "-cq" if connected else "-q", str(n)]
    for bits in subprocess.check_output(command, text=True).splitlines():
        rows = [0]*n
        for (i, j), b in zip(combinations(range(n), 2), bits):
            if b == "0":
                i, j = j, i
            rows[i] |= 1 << j
        yield tuple(rows)


def endpoint_factor(k):
    # Neither orientation of the switched arc is used inside this factor.
    full = (1 << len(k.upper)) - 1
    reverse = tuple(full ^ (1 << i) ^ row for i,row in enumerate(k.upper))
    starts = path_counts(reverse)[1]
    edited = sum(1 << i for i, row in enumerate(k.upper) if row != k.lower[i])
    for mask in sorted(range(1, full+1), key=int.bit_count):
        if mask & edited == edited:
            continue
        for v, count in enumerate(starts[mask]):
            if count == k.diff:
                return mask, v
    return None


def kernels(max_order, require_mark=False):
    seen = set()
    for n in range(5, max_order + 1):
        stats = lru_cache(16384)(profiles)
        for upper in representatives(n, True):
            before = stats(upper)
            for i, j in combinations(range(n), 2):
                lower = list(upper)
                lower[i] ^= 1 << j
                lower[j] ^= 1 << i
                lower = tuple(lower)
                if not strong(lower):
                    continue
                for r, (u, v) in enumerate(zip(before, stats(lower))):
                    key = u[0], u[1], v[2], v[2]-u[2]
                    if u[:2] == v[:2] and key[-1] > 0 and key not in seen:
                        k = Kernel(upper, lower, r, *key)
                        if not require_mark or endpoint_factor(k):
                            seen.add(key)
                            yield k
        stats.cache_clear()


@dataclass(frozen=True)
class Seed:
    height: int
    response: int
    starts: int
    deleted_height: int
    two_paths: int
    start_covers: int
    ending: int

    def transfer(self, k):
        a, b, e = k.h, k.response, k.endpoint
        return Transfer(a*self.height + b*self.response - e*self.starts,
                        a*self.start_covers + b*self.two_paths, a*self.deleted_height,
                        a*(self.deleted_height-self.ending), k.diff*self.starts)


def reindex(rows, order):
    return tuple(sum(1 << j for j, v in enumerate(order) if rows[u] >> v & 1) for u in order)


@lru_cache(None)
def body_data(body):
    return profiles(body)


def signature(rows, rooted):
    """The apex is the last site. Its outgoing neighbors in the body form Q."""
    n = len(rows) - 1
    body = tuple(row & ((1 << n) - 1) for row in rows[:-1])
    data = body_data(body)
    h, _, _, z, _, _, _ = data[0]
    A = sum(row[1] for i, row in enumerate(data) if rows[-1] >> i & 1)
    ending = sum(row[2] for i, row in enumerate(data) if not (rows[-1] >> i & 1))
    H, _, _, _, R, s, _ = rooted
    return Seed(H, R, s, h, z, A, ending)


def extend(rows, word):
    """Append the tail, keeping the mark immediately before the tail in the labels."""
    out = list(rows)
    apex = len(rows) - 1
    for i in range(word.bit_length()):
        new = len(out)
        for v in range(new):
            if v != apex or not (word >> i & 1):
                out[v] |= 1 << new
        out.append((1 << apex) if word >> i & 1 else 0)
    return tuple(out)


def switched(rows, word, kernel):
    W = extend(rows, word)
    b = len(rows) - 1
    n, p = len(kernel.upper), kernel.root
    for core in (kernel.upper, kernel.lower):
        out = [row | (((1 << len(W))-1) << n) for row in core]
        out += [row << n for row in W]
        out[p] ^= 1 << (n+b)
        out[n+b] ^= 1 << p
        yield tuple(out)


def inversions(word):
    value = 0
    while word:
        v = word >> 1
        if not word & 1:
            value += v + (v & 1)
        word = v
    return value


def seeds(max_order):
    for n in range(2, max_order + 1):
        for rows in representatives(n):
            for r, rooted in enumerate(profiles(tuple(rows))):
                if rooted[5]:
                    order = [v for v in range(n) if v != r] + [r]
                    board = reindex(rows, order)
                    yield signature(board, rooted), board, strong(board)


def bank(order):
    entries = {}
    for sig, board, connected in seeds(order):
        entries.setdefault((sig, connected), board)
    return entries


def invert(sig, target):
    # The upper and lower bounds also hold for the empty word.
    delta = target - sig.base
    if delta < 0:
        return
    y_min = max(0, -((sig.odd-delta) // (sig.linear + sig.inversion)))
    y_max = delta // sig.linear
    threshold = isqrt(delta*sig.inversion) // sig.linear
    width = max(1, threshold.bit_length())
    block = 1 << width
    if y_max-y_min+1 <= block:
        for y in range(y_min, y_max+1):
            if sig.height(y, inversions(y)) == target:
                yield y
        return
    for suffix in range(block):
        remainder = target - sig.height(suffix, inversions(suffix))
        if remainder < 0:
            continue
        reverse = int(format(suffix, f"0{width}b")[::-1], 2)
        slope = sig.linear*block + sig.inversion*(block-1-reverse)
        prefix = remainder // slope
        y = prefix*block + suffix
        if sig.height(y, inversions(y)) == target:
            yield y


def literal():
    tests = 0
    for seed, board, connected in seeds(4):
        sig = seed.transfer(six())
        for y in range(8):
            W = extend(board, y)
            H, R, s, _ = right_state(W, len(board)-1)
            low = sig.height(y, inversions(y))
            assert 23*H + 24*R - 10*s == low
            assert 2*s == sig.gap
            assert strong(W) == (bool(y) or connected)
            assert y in invert(sig, low)
            tests += 1
    board = (0, 1)  # The marked second site beats the first.
    sig = signature(board, profiles(board)[-1]).transfer(six())
    for y in (1, 2, 5, 10):
        actual = [path_counts(w)[0][-1] for w in switched(board, y, six())]
        low = sig.height(y, inversions(y))
        assert actual == [low + sig.gap, low]
    for y in (1024, 10247, 77123, 1000001):
        assert y in invert(sig, sig.height(y, inversions(y)))
    ambiguity = (30, 60, 40, 48, 36, 1)
    readings = profiles(ambiguity)[0]
    assert (readings[0], readings[1], readings[2], readings[4], readings[5]) == (27,45,3,27,3)
    for flip in (False, True):
        rows = tuple((63 ^ (1 << i) ^ row) if flip else row for i,row in enumerate(ambiguity))
        # Put the marked site last for the constructor.
        marked = reindex(rows, [1,2,3,4,5,0])
        direct = [path_counts(g)[0][-1] for g in switched(marked, 0, six())]
        assert direct == ([1677,1671] if flip else [1245,1239])
    small = (2, 4, 1)  # Directed triangle, marked at site two.
    small_seed = signature(small, profiles(small)[-1])
    n_kernels = 0
    for k in kernels(7):
        n_kernels += 1
        for word in (0, 1, 5):
            predicted = small_seed.transfer(k)
            p = predicted.height(word, inversions(word))
            output = list(switched(small, word, k))
            assert all(strong(g) for g in output)
            assert [path_counts(g)[0][-1] for g in output] == [p+predicted.gap,p]
    assert n_kernels == 26
    print("literal rooted controls", tests, "full one-arc pairs", 6 + 3*n_kernels,
          "large inverse controls", 4)


def census(entries, cores, limit, gap):
    # Each term of the linear coefficient is nonnegative, with two_paths >= 2.
    f = [inversions(i) for i in range(limit // (2*min(k.response for k in cores)) + 1)]
    reached = [0]*(limit+1)
    bare = set()
    n_classes = 0
    for k in cores:
        signatures = {(s.transfer(k), connected) for s, connected in entries
                      if gap is None or k.diff*s.starts == gap}
        n_classes += len(signatures)
        for s, connected in signatures:
            gap_bit = 1 << (s.gap // 2)
            if connected and s.base <= limit:
                reached[s.base] |= gap_bit
                bare.add(s.base)
            for y in range(1, (limit - s.base) // s.linear + 1):
                h = s.height(y, f[y])
                if h <= limit:
                    reached[h] |= gap_bit
    prime = bytearray([1])*(limit+1)
    prime[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    primes = [p for p in range(3, limit+1, 2) if prime[p] and p != 7]
    pairs = [p for p in primes if p > 3 and 7*p <= limit]
    print("kernels", len(cores), "classes summed over kernels", n_classes, "lower heights", sum(map(bool, reached)), "bare", len(bare))
    print("prime targets", sum(bool(reached[p]) for p in primes), "/", len(primes))
    print("septuple targets", sum(bool(reached[7*p]) for p in pairs), "/", len(pairs))
    print("paired", sum(bool(reached[p] and reached[7*p]) for p in pairs), "/", len(pairs))
    print("paired with the same gap", sum(bool(reached[p] & reached[7*p]) for p in pairs), "/", len(pairs))
    print("common gap, just 2", sum(bool(reached[p] & reached[7*p] & 2) for p in pairs))
    print("first ten missing primes above 80557", [p for p in primes if p>80557 and not reached[p]][:10])
    missing = [p for p in primes if not reached[p]]
    missing_sept = [7*p for p in pairs if not reached[7*p]]
    print("largest misses", missing[-12:], missing_sept[-12:])
    too_low = [h for h in range(1,limit+1,2) if not reached[h]]
    print("last missing odd heights", too_low[-12:])
    for bound in (100, 1000, 10000, 80557, 100000):
        samples = []
        for p in pairs:
            common = reached[p] & reached[7*p]
            if common and p >= bound:
                samples.append((p, 7*p, 2*((common & -common).bit_length()-1)))
                break
        print("first common above or at", bound, samples)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", default=7, type=int)
    parser.add_argument("--limit", default=1_000_000, type=int)
    parser.add_argument("--target", type=int)
    parser.add_argument("--kernels-through", type=int, choices=(5, 6, 7),
                        help="use every balanced strong one-arc kernel through the specified order")
    request = parser.add_mutually_exclusive_group()
    request.add_argument("--gap", type=int)
    request.add_argument("--upper", type=int, help="prescribe the initial height together with --target")
    parser.add_argument("--two-marks", action="store_true",
                        help="require both factors of the loss to be marked starts of disjoint induced tournaments")
    parser.add_argument("--literal", action="store_true", help="count returned boards directly by subset DP")
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--emit", action="store_true", help="emit the kernel and seed data for the C++ census")
    args = parser.parse_args()
    if args.controls:
        literal()
        return
    if args.upper is not None:
        if args.target is None or args.upper <= args.target:
            parser.error("--upper needs a strictly smaller --target")
        args.gap = args.upper - args.target
    entries = bank(args.order)
    cores = list(kernels(args.kernels_through, args.two_marks)) if args.kernels_through else [six()]
    if args.two_marks and not all(endpoint_factor(k) for k in cores):
        raise RuntimeError("a displayed kernel has no physical endpoint factor")
    if args.emit:
        print(len(cores), len(entries))
        for k in cores:
            print(k.h, k.response, k.endpoint, k.diff)
        for s, connected in entries:
            print(s.height, s.response, s.starts, s.deleted_height, s.two_paths,
                  s.start_covers, s.ending, int(connected))
        return
    if args.target is None:
        census(entries, cores, args.limit, args.gap)
        return
    for k in cores:
        for (seed, connected), board in entries.items():
            if args.gap is not None and args.gap != k.diff*seed.starts:
                continue
            s = seed.transfer(k)
            for y in invert(s, args.target):
                if y or connected:
                    boards = list(switched(board, y, k))
                    print("upper, lower", args.target+s.gap, args.target, "gap", s.gap)
                    print("kernel", k)
                    factor = endpoint_factor(k)
                    if factor:
                        print("left induced mask and mark", *factor, "left and right starts", k.diff, seed.starts)
                    print("seed, tail integer", board, y)
                    print("upper rows", boards[0], "lower rows", boards[1])
                    if args.literal:
                        assert all(strong(w) for w in boards)
                        assert [path_counts(w)[0][-1] for w in boards] == [args.target+s.gap, args.target]
                        print("both counts confirmed directly")
                    return
    print("no witness in the specified bank")


if __name__ == "__main__":
    main()
