"""Paired-black endpoint census using affine equations on a Hamilton frame."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
import json


def reversing_involutions(n):
    """All involutions with the at most one fixed site allowed by tournaments."""
    def match(free, perm):
        if not free:
            yield tuple(perm)
            return
        u, *others = free
        for j, v in enumerate(others):
            perm[u], perm[v] = v, u
            yield from match(others[:j] + others[j+1:], perm)

    for fixed in (range(n) if n % 2 else [None]):
        yield from match([i for i in range(n) if i != fixed], list(range(n)))


def frame(n):
    pairs = list(combinations(range(n), 2))
    return {e: 1 << i for i, e in enumerate(e for e in pairs if e[1] > e[0]+1)}


def family(n, perm, bits):
    """Affine chord signings with a specified reversing involution. Zero bits follow the order."""
    origin, directions = 0, []
    for i, j in combinations(range(n), 2):
        x, y = perm[i], perm[j]
        image = tuple(sorted((x, y)))
        if (i, j) > image:
            continue
        # b_ij xor b_image is 1 if labels preserve order, 0 if they reverse it.
        rhs = int(x < y)
        first, second = bits.get((i, j), 0), bits.get(image, 0)
        if (i, j) == image:
            assert not rhs
            if first:
                directions.append(first)
        elif not (first or second):
            if rhs:
                return None
        elif first and second:
            origin |= second if rhs else 0
            directions.append(first | second)
        elif rhs:
            origin |= first | second
    return origin, directions


def members(origin, directions):
    block = [origin]
    for delta in directions:
        block += [x ^ delta for x in block]
    return block


def mass_census(n):
    bits = frame(n)
    size = 1 << len(bits)
    # Pad the two-bit universe at order three to a whole byte.
    if size < 8:
        assert n == 3
        return size, size, size, 0, 0, 0
    families = [affine for perm in reversing_involutions(n)
                if (affine := family(n, perm, bits)) is not None]
    sc, joint = count_complements(families, len(bits))
    blue = 1 << ((n-1)**2 // 4)
    mm, mn, nn = (joint-blue)//4, (sc-joint)//2, (size-2*sc+joint)//4
    assert 4*(mm+mn+nn)+blue == size and 4*mm+blue == joint and 4*mm+2*mn+blue == sc
    return sc, joint, blue, mm, mn, nn


def count_complements(families, chord_count):
    # Hold at most two complementary prefixes at once. Each generator affects
    # a disjoint set of coordinates, so conditioning a family on a prefix is exact.
    width = min(chord_count, 27)
    low = (1 << width) - 1
    last = (1 << (chord_count-width)) - 1
    patterns = []
    for origin, directions in families:
        tails = [d for d in directions if d <= low]
        high = [d for d in directions if d > low]
        for start in members(origin, high):
            patterns.append((start >> width, start & low, tails))

    grouped = {}
    for prefix, offset, tails in patterns:
        grouped.setdefault(prefix, []).append((offset, tails))
    def get(prefix):
        marked = bytearray((1 << width) // 8)
        for offset, tails in grouped.get(prefix, []):
            for x in members(offset, tails):
                marked[x >> 3] |= 1 << (x & 7)
        return marked

    bit_reversal = bytes(int(format(x, '08b')[::-1], 2) for x in range(256))
    sc = joint = 0
    for prefix in range((last+2)//2):
        first = get(prefix)
        second = get(last-prefix) if last else first
        a = int.from_bytes(first, 'little')
        # Big-endian byte order and within-byte reversal send x to low XOR x.
        b = int.from_bytes(second.translate(bit_reversal), 'big')
        sc += a.bit_count() + (b.bit_count() if last else 0)
        joint += (2 if last else 1) * (a & b).bit_count()
    return sc, joint


def alternating_components(sigma, tau):
    """Vertex orbits. For a genuine alternating polygon, list sites in cyclic order."""
    seen = set()
    for root in range(len(sigma)):
        if root in seen:
            continue
        orbit, todo = set(), [root]
        while todo:
            v = todo.pop()
            if v not in orbit:
                orbit.add(v)
                todo.extend((sigma[v], tau[v]))
        seen |= orbit
        if any(sigma[v] == v or tau[v] == v for v in orbit):
            continue
        word = [root]
        while len(word) < len(orbit):
            v = word[-1]
            word.append((sigma if len(word) % 2 else tau)[v])
        yield word


def joint_dimension(sigma, tau):
    """Solve the simultaneous equations with zero bits on every consecutive pair."""
    n = len(sigma)
    neighbors = {e: [] for e in combinations(range(n), 2)}
    def pinned(e):
        return e[1] == e[0] + 1
    for edge in neighbors:
        for perm, opposite in ((sigma, False), (tau, True)):
            i, j = (perm[v] for v in edge)
            image = tuple(sorted((i, j)))
            relative = (i < j) ^ (opposite and (pinned(edge) != pinned(image)))
            neighbors[edge].append((image, relative))
    labels, dimension = {}, 0
    for start in neighbors:
        if start in labels:
            continue
        anchors = set()
        labels[start] = 0
        todo = [start]
        while todo:
            edge = todo.pop()
            if pinned(edge):
                anchors.add(labels[edge])
            for image, rel in neighbors[edge]:
                expected = labels[edge] ^ rel
                if image in labels:
                    if labels[image] != expected:
                        return None
                else:
                    labels[image] = expected
                    todo.append(image)
        if len(anchors) > 1:
            return None
        if not anchors:
            dimension += 1
    return dimension


def constructive_families():
    def outside(p):
        return (len(p)+1,) + tuple(i+1 for i in p) + (0,)
    cores = (
        ((1,0,2,4,3), (3,2,1,0,4), lambda k: k*k),
        ((1,0,3,2,5,4), (5,2,1,4,3,0), lambda k: k*k+k+1),
    )
    for sigma, tau, dimension in cores:
        for k in range(6):
            assert joint_dimension(sigma, tau) == dimension(k)
            sigma, tau = outside(sigma), outside(tau)
    bits = frame(5)
    perm = (2,1,0,4,3)
    assert 52 in members(*family(5,perm,bits))
    def beats(i,j):
        if i>j:
            return not beats(j,i)
        return not (52 & bits.get((i,j),0))
    assert beats(0,1) and beats(4,1)
    assert [sum(beats(i,j) for j in range(5) if i!=j) for i in (0,4)] == [3,3]


def verify_diameters(n):
    bits, witnesses = frame(n), {}
    full = (1 << len(bits)) - 1
    for perm in reversing_involutions(n):
        affine = family(n, perm, bits)
        if affine:
            for t in members(*affine):
                witnesses.setdefault(t, []).append(perm)
    flags = Counter()
    example = None
    reversal = tuple(reversed(range(n)))
    for t, first in witnesses.items():
        if reversal in first:
            continue
        for sigma in first:
            for tau in witnesses.get(full ^ t, []):
                for polygon in alternating_components(sigma, tau):
                    size = len(polygon)
                    if size % 4 == 0:
                        diameters = [tuple(sorted((polygon[i],polygon[i+size//2])))
                                     for i in range(size//2)]
                        framed = [edge for edge in diameters if edge not in bits]
                        assert len(framed) % 2
                        flags[size, len(framed)] += 1
                        if example is None:
                            example = (t, sigma, tau, polygon, framed)
    return sorted(flags.items()), example


def atlas_five():
    source = Path(__file__).resolve().parents[1] / 'merged_metagraph_black_quotient_bridges_20261020'
    d = json.loads((source / 'census_n5.json').read_text())
    nodes = d['nodes']
    def key(u):
        return (nodes[u]['mass'],nodes[u]['blue'])
    for u, v, count in d['paired_black_edges']:
        print('endpoints (mass, blue flags)', key(u), key(v), count)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--max-n', type=int, default=9, choices=range(4,11))
    args = parser.parse_args()
    constructive_families()
    atlas_five()
    for n in range(3,args.max_n+1):
        print('n, SC flags, both SC, blue flags, MX-MX, MX-NS, NS-NS:', n, *mass_census(n), flush=True)
        if n in (5,6,7):
            print('diameter witnesses (with multiplicity) and first:', verify_diameters(n), flush=True)
