"""Construct disjoint minimum-size XOR blocks in both Platonic polar pairs."""
from collections import Counter
from functools import reduce
from operator import xor

from pentad_automata import multiply, remainder


def power(base, exponent, polynomial):
    result = 1
    while exponent:
        if exponent & 1:
            result = remainder(multiply(result, base), polynomial)
        base = remainder(multiply(base, base), polynomial)
        exponent >>= 1
    return result


def orbit(generator, length, polynomial):
    values = [1]
    for _ in range(1, length):
        values.append(remainder(multiply(values[-1], generator), polynomial))
    assert len(set(values)) == length
    assert remainder(multiply(values[-1], generator), polynomial) == 1
    return values


def shortest_blocks(q, polynomial):
    lower_order, upper_order = q + 1, q*q + 1
    upper = orbit(2, upper_order, polynomial)
    # The two groups intersect in 1. Search the full field for a lower generator.
    exponent = (q**4 - 1) // lower_order
    for seed in range(2, q**4):
        generator = power(seed, exponent, polynomial)
        if generator != 1:
            break
    lower = sorted(orbit(generator, lower_order, polynomial))
    upper_set = set(upper)
    assert set(lower) & upper_set == {1}
    pairs = {upper[i] ^ upper[-i]: (upper[i], upper[-i])
             for i in range(1, (upper_order + 1)//2)}
    blocks = {1: (1,)}
    blocks.update((z, pairs[z]) for z in lower if z in pairs)
    used = {unit for block in blocks.values() for unit in block}
    for z in lower:
        if z in blocks:
            continue
        free = [u for u in upper if u not in used]
        free_set = set(free)
        for i, first in enumerate(free):
            target = z ^ first
            pair = next(((second, target ^ second) for second in free[i+1:]
                         if (target ^ second) in free_set), None)
            if pair is not None:
                blocks[z] = (first, *pair)
                used.update(blocks[z])
                break
        assert z in blocks
    assert set(blocks) == set(lower)
    assert all(reduce(xor, block) == z for z, block in blocks.items())
    assert len(used) == sum(map(len, blocks.values())) and used <= upper_set
    counts = Counter(map(len, blocks.values()))
    print(f'q={q} singles={counts[1]} pairs={counts[2]} triples={counts[3]} sites={len(used)}')
    return counts


if __name__ == '__main__':
    assert shortest_blocks(4, 0x139) == {1: 1, 2: 4}
    assert shortest_blocks(256, 0x100210801) == {1: 1, 2: 144, 3: 112}
