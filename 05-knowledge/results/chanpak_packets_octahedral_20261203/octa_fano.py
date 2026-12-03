"""Reproduce zero counts and Fano-plane reconstruction for octahedral sums."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd


POINTS = tuple(range(7))
STANDARD = tuple(sorted((x-1, y-1, (x ^ y)-1)
                        for x, y in combinations(range(1, 8), 2) if x ^ y > y))


def relabel(plane, perm):
    return tuple(sorted(tuple(sorted(perm[i] for i in line)) for line in plane))


PLANES = sorted({relabel(STANDARD, perm) for perm in permutations(POINTS)})
PLANE_INDEX = {plane: i for i, plane in enumerate(PLANES)}


def adjacent_action(i):
    perm = list(POINTS)
    perm[i], perm[i+1] = perm[i+1], perm[i]
    return [PLANE_INDEX[relabel(plane, perm)] for plane in PLANES]


SWAPS = [adjacent_action(i) for i in range(6)]


@lru_cache(None)
def plane_representatives(equal_positions):
    """Fix a sorted weight list, then quotient by permutations of equal weights."""
    unseen = set(range(len(PLANES)))
    result = []
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        orbit = [root]
        for plane in orbit:
            for i in equal_positions:
                neighbor = SWAPS[i][plane]
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    orbit.append(neighbor)
        result.append(PLANES[root])
    return result


def representatives(weights):
    return plane_representatives(tuple(i for i in range(6) if weights[i] == weights[i+1]))


def deck(weights, plane=STANDARD):
    return tuple(sorted(sum(weights[i] for i in line) for line in plane))


def check_palette_theorem():
    assert len(PLANES) == 30
    for palette in [(0, 1, 2), (0, 2, 3), (0, 1, 3), (0, 1, 4)]:
        decks = [deck(weights, plane)
                 for weights in combinations_with_replacement(palette, 7)
                 for plane in representatives(weights)]
        assert len(decks) == len(set(decks)) == 60
    one = (0, 0, 0, 0, 2, 2, 2)
    two = (0, 0, 0, 1, 1, 1, 3)
    assert deck(one) == deck(two) == (0, 2, 2, 2, 4, 4, 4)


def relation(x, y):
    difference = [a-b for a, b in zip(x, y)]
    scale = gcd(*difference)
    if next(v for v in difference if v) < 0:
        scale = -scale
    return tuple(v//scale for v in difference)


def four_palette_strata():
    """Test all equality patterns of triple sums on the palette (0,1,s,t)."""
    types = list(combinations_with_replacement(range(4), 3))
    coordinates = [tuple(triple.count(i) for i in (1, 2, 3)) for triple in types]
    type_ids = {triple: i for i, triple in enumerate(types)}
    patterns = []
    for weights in combinations_with_replacement(range(4), 7):
        for plane in representatives(weights):
            triples = (tuple(sorted(weights[i] for i in line)) for line in plane)
            patterns.append(tuple(type_ids[triple] for triple in triples))

    def count_decks(labels):
        return len({tuple(sorted(labels[i] for i in p)) for p in patterns})

    assert len(patterns) == count_decks(list(range(len(types)))) == 264
    lines = {relation(u, v) for u, v in combinations(coordinates, 2)}
    defective = set()
    for line in lines:
        # Two types have equal readings iff their difference is in this span.
        labels = []
        for i, u in enumerate(coordinates):
            labels.append(next((j for j, v in enumerate(coordinates[:i])
                                if relation(u, v) == line), i))
        if count_decks(labels) < len(patterns):
            defective.add(line)
    assert defective == {(0,0,1), (0,1,-1), (0,1,0), (1,-1,0), (1,0,-1), (1,0,0)}
    vertices = set()
    for (a,b,c), (d,e,f) in combinations(lines, 2):
        det = b*f-c*e
        if det:
            s, t = Fraction(c*d-a*f, det), Fraction(a*e-b*d, det)
            if 1 < s < t:
                vertices.add((s,t))
    assert (len(lines), len(vertices)) == (61, 37)
    ambiguous = {}
    for s, t in vertices:
        count = count_decks([a+b*s+c*t for a, b, c in coordinates])
        if count < len(patterns):
            ambiguous[s,t] = count
    assert ambiguous == {(2,3): 244}
    print('Four prescribed real weights: only an arithmetic progression fails (244 decks for 264 orbits).')


def octahedral_terms(bound):
    terms = []
    j = 0
    while (value := (2*j**3 + j)//3) <= bound:
        terms.append(value)
        j += 1
    return terms


def layers(terms, bound):
    result = [1]
    mask = (1 << (bound+1))-1
    for _ in range(7):
        nxt = 0
        for value in terms:
            nxt |= result[-1] << value
        result.append(nxt & mask)
    return result


def multisets(target, slots, first, terms, reachable):
    if slots == 0:
        if target == 0:
            yield ()
        return
    if not (reachable[slots] >> target) & 1:
        return
    for i in range(first, len(terms)):
        value = terms[i]
        if slots*value > target:
            break
        for tail in multisets(target-value, slots-1, i, terms, reachable):
            yield (value,) + tail


def census():
    bound = 11579
    terms = octahedral_terms(bound)
    available = set(terms)
    assert len(terms) == 26 and not any(2*b-a in available for a, b in combinations(terms, 2))
    reach = layers(terms, bound)
    assert reach[7] == (1 << (bound+1))-1
    difficult = [n for n in range(1, bound+1) if not (reach[5] >> n) & 1]
    seven = [n for n in difficult if not (reach[6] >> n) & 1]
    assert seven == [17, 35, 55, 61, 73, 79, 80, 200, 206, 213, 225, 309]
    assert len(difficult) == 180
    only_one_zero = []
    orbits = Counter()
    multis = Counter()
    for n in difficult:
        decks = set()
        zero_counts = set()
        minimum = 7 if n in seven else 6
        for weights in multisets(n, 7, 0, terms, reach):
            zeros = weights.count(0)
            zero_counts.add(zeros)
            multis[minimum, zeros] += 1
            for plane in representatives(weights):
                y = deck(weights, plane)
                assert y not in decks
                decks.add(y)
                orbits[minimum, zeros] += 1
        if zero_counts == {1}:
            only_one_zero.append(n)
    assert only_one_zero == [11, 16, 29, 34, 36, 49, 54, 67, 72, 74, 128, 212, 219]
    assert multis == {(6,1): 660, (6,0): 1396, (7,0): 20}
    assert orbits == {(6,1): 7091, (6,0): 12702, (7,0): 53}
    x = (0, 1, 85, 1, 231, 6, 231)
    y = (1, 1, 6, 85, 85, 146, 231)
    assert sum(x) == sum(y) == 555 and all(v in terms for v in x+y)
    assert tuple(sorted((Counter(deck(x)) & Counter(deck(y))).elements())) == (8, 232, 237, 317, 322)
    print(f'{len(difficult)} hard targets; {len(only_one_zero)} force one zero, 155 allow both, 12 force none.')
    print(f'Multisets by (minimum cost, zero count): {dict(sorted(multis.items()))}')
    print(f'Fano orbits by (minimum cost, zero count): {dict(sorted(orbits.items()))}')
    print(f'Distinct unordered line decks: {sum(orbits.values())}. Five-readout collision at 555.')


if __name__ == '__main__':
    check_palette_theorem()
    four_palette_strata()
    census()
