"""Secant cycles at the calibrated plane orders, and their forced odd unions."""
from collections import Counter
from itertools import combinations, permutations, product


def cyclic_lines(v, size):
    for tail in combinations(range(1, v), size - 1):
        marks = (0, *tail)
        if len({(a - b) % v for a in marks for b in marks if a != b}) == v - 1:
            return [frozenset((a + i) % v for a in marks) for i in range(v)]
    raise ValueError("no difference set")


def secant_system(v, size):
    lines = cyclic_lines(v, size)
    for arc in combinations(range(v), size):
        if all(len(line.intersection(arc)) <= 2 for line in lines):
            secants = [line for line in lines if len(line.intersection(arc)) == 2]
            return lines, arc, secants
    raise ValueError("no arc of prescribed size")


def odd_unions(lines):
    masks = [sum(1 << x for x in line) for line in lines]
    support = {0}
    for mask in masks:
        support.update({w | mask for w in support})
    return Counter(w.bit_count() for w in support if w.bit_count() % 2)


def fano_completions(secants):
    vertices = sorted(set.union(*(set(line) for line in secants)))
    triples = [sorted(line) for line in secants]
    unoriented = [pair for pair in combinations(vertices, 2)
                  if not any(set(pair) <= line for line in secants)]
    paths = list(permutations(vertices))
    histogram = Counter()
    for bits in product((0, 1), repeat=len(triples) + len(unoriented)):
        arrows = set()
        for (a, b, c), flag in zip(triples, bits):
            cycle = [(a, b), (b, c), (c, a)]
            arrows.update((v, u) if flag else (u, v) for u, v in cycle)
        for (a, b), flag in zip(unoriented, bits[len(triples):]):
            arrows.add((b, a) if flag else (a, b))
        h = sum(all(pair in arrows for pair in zip(p, p[1:])) for p in paths)
        histogram[h] += 1
    return sorted(histogram.items())


if __name__ == '__main__':
    for v, size in ((7, 3), (21, 5)):
        lines, arc, secants = secant_system(v, size)
        counts = odd_unions(secants)
        print(v, "difference set", sorted(lines[0]), "arc", arc,
              "secants", len(secants), "forced odd supports", sorted(counts.items()),
              "H lower bound", 1 + 2 * sum(counts.values()))
        if v == 7:
            print("Six-site completions (H, frequency)", fano_completions(secants))
    assert pow(2, 105, 211) == 210
