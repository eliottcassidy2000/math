"""Exact four-row lift certificate and optional single-plane witness constructor."""
import argparse
from functools import lru_cache
from itertools import combinations_with_replacement, product


BITS = tuple(product(range(2), repeat=4))
EVEN = tuple(bits for bits in BITS if sum(bits) % 2 == 0)
TYPES = tuple(combinations_with_replacement(range(8), 4))


def collatz(n):
    return (3*n + 1)//2 if n % 2 else n//2


def parity_code(h, n):
    word = 0
    for bit in range(h):
        word |= (n % 2) << bit
        n = collatz(n)
    return word


def xor4(values):
    a, b, c, d = values
    return a ^ b ^ c ^ d


def abstract_child(types, high, lift):
    child = []
    for typ, next_bit, bit in zip(types, high, lift):
        odd_count_parity, tail = divmod(typ, 4)
        tail += 4*next_bit + (3 if odd_count_parity else 1)*bit
        child_parity = odd_count_parity ^ (tail % 2)
        child.append(4*child_parity + collatz(tail) % 4)
    return tuple(sorted(child))


@lru_cache(maxsize=1)
def certificate():
    # Collect every possible successor by required output bit and by revealed
    # high bits. Duplicate requirements can be removed without changing "all".
    requirements = [{}, {}]
    successor_lists = {}
    for types in TYPES:
        clauses = [set(), set()]
        successor_lists[types] = []
        for high in BITS:
            outcomes = [set(), set()]
            labeled = []
            for lift in EVEN:
                child = abstract_child(types, high, lift)
                outcomes[xor4(child) % 2].add(child)
                labeled.append((xor4(child) % 2, child))
            successor_lists[types].append(labeled)
            for bit in range(2):
                clauses[bit].add(frozenset(outcomes[bit]))
        for bit in range(2):
            requirements[bit][types] = clauses[bit]

    def predecessor(bit, target):
        return frozenset(types for types in TYPES
                         if all(choices & target for choices in requirements[bit][types]))

    family = [frozenset(TYPES)]
    transitions = []
    for target in family:
        row = []
        for bit in range(2):
            pred = predecessor(bit, target)
            if pred not in family:
                family.append(pred)
            row.append(family.index(pred))
        transitions.append(tuple(row))
    assert [len(s) for s in family] == [330, 298, 292, 294, 276]
    assert transitions == [(1, 2), (3, 4), (3, 4), (3, 4), (3, 4)]
    assert all((0, 0, 5, 6) in s for s in family)
    minima = []
    for current, following in product(range(2), repeat=2):
        target = family[3 + following]
        minima.append(min(sum(bit == current and child in target for bit, child in choices)
                          for types in family[3 + current] for choices in successor_lists[types]))
    assert minima == [2, 1, 2, 2]
    return family, transitions


def construct(h, syndrome):
    if h < 2 or not 0 <= syndrome < 1 << h or syndrome % 4:
        raise ValueError("require h >= 2 and an h-bit multiple of four")
    if syndrome == 0:
        top = 1 << (h-1)
        return [0, 1, top, top+1]
    leading_bit = (syndrome & -syndrome).bit_length()-1
    shift = leading_bit-2
    depth = h-shift
    target = syndrome >> shift
    family, transitions = certificate()

    # Each suffix set describes exactly the robust abstract requirement for
    # that suffix. The starting state has raw prefixes of length two.
    suffix = {depth: 0}
    for j in range(depth-1, 2, -1):
        suffix[j] = transitions[suffix[j+1]][target >> j & 1]
    raw = [0, 1, 2, 3]
    odd_counts = [0, 1, 1, 2]
    tails = [0, 1, 2, 8]
    for j in range(2, depth-1):
        required = target >> (j+1) & 1
        typ = [4*(m % 2) + t % 4 for m, t in zip(odd_counts, tails)]
        high = [(t >> 2) & 1 for t in tails]
        for lift in EVEN:
            child = abstract_child(typ, high, lift)
            if xor4(child) % 2 == required and child in family[suffix[j+2]]:
                break
        else:
            raise AssertionError("missing certified lift")
        for i, digit in enumerate(lift):
            raw[i] += digit << j
            arg = tails[i] + 3**odd_counts[i] * digit
            odd_counts[i] += arg % 2
            tails[i] = collatz(arg)
    plane = [r << shift for r in raw]
    assert len(set(plane)) == 4 and xor4(plane) == 0
    assert xor4(parity_code(h, x) for x in plane) == syndrome
    return plane


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("depth", type=int, nargs="?")
    parser.add_argument("syndrome", type=lambda s: int(s, 0), nargs="?")
    args = parser.parse_args()
    sets, transitions = certificate()
    print("subset sizes", [len(s) for s in sets], "predecessors", transitions)
    if args.depth is not None and args.syndrome is not None:
        print("plane", construct(args.depth, args.syndrome))
        return
    if args.depth is not None or args.syndrome is not None:
        parser.error("give both depth and syndrome")
    for h in range(2, 11):
        for v in range(0, 1 << h, 4):
            plane = construct(h, v)
            assert xor4(parity_code(h, x) for x in plane) == v
    for h in range(2, 8):
        diffs = {parity_code(h, 2*x) ^ parity_code(h, 2*x+1)
                 for x in range(1 << (h-1))}
        missing = set(range(0, 1 << h, 4)) - {x ^ y for x in diffs for y in diffs}
        assert missing == ({76} if h == 7 else set())
    print("Checked 511 target/depth pairs through 10 bits and the adjacent-edge obstruction.")
    print("7-bit plane for 76:", construct(7, 76))


if __name__ == "__main__":
    main()
