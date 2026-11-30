"""Literal graphs and exhaustive controls for POLLOCK.md (Python standard library)."""
from itertools import combinations, product
from math import comb


def require(test, message):
    if not test:
        raise ValueError(message)


def tetra(m):
    """The atom indexed m-1, including the neutral block at m=1."""
    return comb(m + 1, 3)


def graph(blocks, bits):
    """Return outgoing masks, ordered free pairs, and wrapper offset."""
    size = 2 * sum(blocks)
    rows = [0] * (size + 4)
    pairs = []
    offset = 0
    for m in blocks:
        for i in range(2 * m):
            v = offset + i
            for step in range(1, m):
                rows[v] |= 1 << (offset + (i + step) % (2 * m))
            for w in range(offset + 2*m, size):
                rows[v] |= 1 << w
            if i < m:
                w = v + m
                if bits >> len(pairs) & 1:
                    rows[w] |= 1 << v
                else:
                    rows[v] |= 1 << w
                pairs.append((v, w))
        offset += 2 * m
    for i in range(4):
        root = size + i
        for j in range(i + 1, 4):
            rows[root] |= 1 << (size + j)
        for v in range(size):
            if i % 2:
                rows[root] |= 1 << v
            else:
                rows[v] |= 1 << root
    return rows, pairs, size


def probes(blocks):
    """Build fixed spanning paths in edge-coordinate order, independent of orientation."""
    size = 2 * sum(blocks)
    for target, m in enumerate(blocks):
        if m == 1:
            chunks = ([0], [], [1])
        elif m == 2:
            chunks = ([0, 1], [3], [2])
        else:
            path = list(range(m - 2)) + [m - 1] + list(range(m + 1, 2*m)) + [m - 2, m]
            chunks = (path[:1], path[1:-1], path[-1:])
        for rotation in range(m):
            passes = [[], [], []]
            offset = 0
            for i, half in enumerate(blocks):
                if i == target:
                    for dest, chunk in zip(passes, chunks):
                        dest.extend(offset + (v + rotation) % (2*m) for v in chunk)
                else:
                    first = int(i < target)
                    passes[first].append(offset)
                    passes[first + 1].extend(range(offset + 1, offset + 2*half))
                offset += 2*half
            yield passes[0] + [size, size + 1] + passes[1] + [size + 2, size + 3] + passes[2]


def cyclic_triples(rows):
    return sum(1 for a, b, c in combinations(range(len(rows)), 3)
               if (rows[a] >> b & 1) == (rows[b] >> c & 1) == (rows[c] >> a & 1))


def verify_bank(blocks):
    zero_rows, pairs, size = graph(blocks, 0)
    paths = list(probes(blocks))
    require(len(paths) == len(pairs), "one global readout per bit")
    free = {frozenset(pair) for pair in pairs}
    for (x, y), path in zip(pairs, paths):
        require((path[0], path[-1]) == (x, y), "designated endpoints")
        require(sorted(path) == list(range(size + 4)), "spanning permutation")
        for a, b in zip(path, path[1:]):
            require(zero_rows[a] >> b & 1 and frozenset((a,b)) not in free, "fixed path arc")
    dimension = len(pairs)
    full = (1 << dimension) - 1
    corners = range(full + 1) if dimension <= 8 else [0, full, full // 3, full // 5]
    payload = 2 * sum(map(tetra, blocks))
    for bits in corners:
        rows, _, _ = graph(blocks, bits)
        require(cyclic_triples(rows) == payload + 3 * size, "exact triangle payload")
        require(all(((rows[y] >> x) & 1) == ((bits >> i) & 1)
                    for i, (x, y) in enumerate(pairs)), "observed closure bits")


def verify_flat_cubes(n):
    """All partial orientations of K_n, checked against every completed corner."""
    edges = list(combinations(range(n), 2))
    totals = []
    for orientation in range(1 << len(edges)):
        rows = [0] * n
        for i, (a, b) in enumerate(edges):
            u, v = (b,a) if orientation >> i & 1 else (a,b)
            rows[u] |= 1 << v
        totals.append(cyclic_triples(rows))
    flat = 0
    for status in product((0, 1, 2), repeat=len(edges)):
        fixed = sum(1 << i for i, s in enumerate(status) if s == 1)
        free = sum(1 << i for i, s in enumerate(status) if s == 2)
        degrees = [0] * n
        marked = []
        for s, (a, b) in zip(status, edges):
            if s == 2:
                marked.append((a,b))
            else:
                degrees[b if s else a] += 1
        endpoints = [v for edge in marked for v in edge]
        criterion = (len(set(endpoints)) == len(endpoints)
                     and all(degrees[a] == degrees[b] for a,b in marked))
        corner = free
        while corner and totals[fixed | corner] == totals[fixed]:
            corner = (corner - 1) & free
        require((corner == 0) == criterion, "flat-cube characterization")
        flat += criterion
    return flat


def verify_trade():
    slots = 11
    word = 0b11001001010
    values = []
    for blocks in ((1,3,3,3,1), (2,2,2,4,1)):
        rows, pairs, size = graph(blocks, word)
        # Map the first endpoint to 2i and its partner to 2i+1 in both states.
        labels = list(range(size + 4))
        for i, (a,b) in enumerate(pairs):
            labels[a], labels[b] = 2*i, 2*i + 1
        marked = [(labels[p[0]], labels[p[-1]]) for p in probes(blocks)]
        require(marked == [(2*i,2*i + 1) for i in range(slots)], "common physical pairs")
        observed = sum(((rows[b] >> a) & 1) << i for i, (a,b) in enumerate(pairs))
        require(observed == word, "transported orientation word")
        values.append(cyclic_triples(rows))
    require(values == [90,92], "tetrahedral trade with transported orientations")


if __name__ == "__main__":
    for n in range(2, 6):
        print(f"K_{n}: {verify_flat_cubes(n)} flat faces of {3 ** comb(n,2)}")
    banks = [(m,) for m in range(1, 13)]
    banks += list(product(range(1, 4), repeat=3))
    banks += [(4, 3, 2, 2, 2), (1, 2, 1, 4, 1, 3, 2, 2, 1), (1,)*20]
    for bank in banks:
        verify_bank(bank)
    require(sum(map(tetra, (4,3,2,2,2))) == 17, "17 five-summand certificate")
    require(17 not in {sum(xs) for xs in product((0,1,4,10), repeat=4)}, "17 needs five")
    verify_trade()
    print(f"{len(banks)} wrapped banks pass the literal triangle and fixed Hamilton path tests")
    print("The order-26 trade changes 90 triangles to 92 on the same 11 bit addresses")
