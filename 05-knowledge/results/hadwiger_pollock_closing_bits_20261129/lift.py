"""Score-preserving doubles, spanning closure probes, and the mixed target 400."""
from itertools import combinations, permutations, product
from math import comb


def require(test, message):
    if not test:
        raise ValueError(message)


def tournament(n, direction):
    rows = [0] * n
    for i, j in combinations(range(n), 2):
        tail, head = (i, j) if direction(i, j) else (j, i)
        rows[tail] |= 1 << head
    return rows


def arc(rows, i, j):
    return bool(rows[i] & (1 << j))


def lift(base):
    def forward(i, j):
        if i // 2 == j // 2:
            return True
        base_forward = arc(base, i // 2, j // 2)
        return base_forward if i % 2 != j % 2 else not base_forward
    return tournament(2 * len(base), forward)


def literal_triangles(rows):
    return sum(arc(rows, i, j) == arc(rows, j, k) == arc(rows, k, i)
               for i, j, k in combinations(range(len(rows)), 3))


def decode(rows):
    """Return scores and partners detected from arcs, without supplied pair labels."""
    n = len(rows)
    high = [i for i, row in enumerate(rows) if row.bit_count() == n // 2]
    low = set(range(n)) - set(high)
    partners = []
    for i in high:
        candidates = [j for j in low if arc(rows, i, j)
                      and all(arc(rows, i, k) != arc(rows, j, k)
                              for k in range(n) if k not in (i, j))]
        require(len(candidates) == 1, "opposite external contacts")
        partners.append(candidates[0])
    return high, partners


def is_path(rows, word):
    return len(word) == len(rows) and len(set(word)) == len(rows) and all(
        arc(rows, i, j) for i, j in zip(word, word[1:]))


def paired(word):
    return [x for v in word for x in (2*v, 2*v + 1)]


def check_lifts():
    inputs = 0
    for n in range(1, 6):
        edges = list(combinations(range(n), 2))
        for settings in product((False, True), repeat=len(edges)):
            bits = dict(zip(edges, settings))
            base = tournament(n, lambda i, j: bits[i, j])
            rows = lift(base)
            high, low = decode(rows)
            require(high == list(range(0, 2*n, 2)) and low == [i+1 for i in high],
                    "intrinsic partners")
            require(all(arc(rows, 2*i, 2*j) != bits[i, j]
                        for i, j in edges), "decoded source")
            require(literal_triangles(rows) == 2*comb(n+1, 3), "tetrahedral height")
            for path in permutations(range(n)):
                word = paired(path)
                require(is_path(base, path) == is_path(rows, word), "path equivalence")
                if n > 1 and is_path(base, path):
                    require(arc(base, path[-1], path[0]) == arc(rows, word[-1], word[0]),
                            "final edge")
            inputs += 1
    print(f"All {inputs} labelled tournaments through order 5 passed the lift tests.")


def check_portal_lift():
    # Six spine vertices, then the two portals. Each nonconsecutive pair is free.
    spine, x, y = list(range(6)), 6, 7
    free = [(i, j) for i, j in combinations(spine, 2) if j > i+1]
    for word in product((False, True), repeat=len(free)):
        bits = dict(zip(free, word))
        def forward(i, j):
            if j == x:
                return i == spine[-1]
            if j == y:
                return i == x or i != spine[0]
            return bits.get((i, j), True)
        rows = lift(tournament(8, forward))
        require(literal_triangles(rows) == 168, "portal-bank height")
        for i, j in free:
            path = paired(spine[j:] + [x] + spine[i+1:j] + [y] + spine[:i+1])
            require(is_path(rows, path), "paired portal path")
            require(arc(rows, path[-1], path[0]) == bits[i, j], "portal closure")
    print("All 1024 states of ten fixed spanning probes on 16 vertices, c3 = 168.")


def mixed_host(contacts, coins):
    n = 5
    data = dict(zip(((0, 1), (0, 2), (1, 2)), contacts))
    coin_ports = ((0, 3), (1, 3), (2, 3), (0, 4))
    data.update(zip(coin_ports, coins))
    def group(i):
        return 0 if i < n else (1 if i < 2*n-1 else 2)
    def forward(i, j):
        a, b = group(i), group(j)
        if a == b:
            return not data.get((i, j), False) if a == 0 else True
        return (a + 1) % 3 == b
    return lift(tournament(3*n - 2, forward)), data


def probe(i, j):
    order = [i] + [k for k in range(5) if k not in (i, j)] + [j]
    word = []
    for k, d in enumerate(order[:-1]):
        word.extend((d, 5+k, 9+k))
    return paired(word + [j])


def join_and_cap(blocks):
    blocks_of = [b for b, rows in enumerate(blocks) for _ in rows]
    n = len(blocks_of)
    starts = [sum(len(rows) for rows in blocks[:b]) for b in range(len(blocks))]
    def forward(i, j):
        if j >= n:
            return i == n or j == n
        b, c = blocks_of[i], blocks_of[j]
        return b < c or (b == c and arc(blocks[b], i - starts[b], j - starts[b]))
    return tournament(n + 2, forward)


def check_mixed_target():
    fillers = [lift(tournament(m, lambda i, j: True)) for m in (6, 2)]
    checked = 0
    for contacts in ((1, 0, 1), (1, 1, 1)):
        for coins in product((0, 1), repeat=4):
            first, data = mixed_host(contacts, coins)
            rows = join_and_cap([first] + fillers)
            require((len(rows), literal_triangles(rows)) == (44, 842), "target 400")
            for i, j in combinations(range(5), 2):
                local = probe(i, j)
                # Split the first block after its first vertex, traverse the later
                # two blocks in their paired paths, then pass through the cap.
                whole = local[:1] + list(range(26, 44)) + local[1:]
                require(is_path(rows, whole), "fixed path in all 44 vertices")
                require(arc(rows, whole[-1], whole[0]) == bool(data.get((i, j))),
                        "geometric or biased closure")
                checked += 1
    print(f"Target 400 passed at all 32 settings, with {checked} spanning closures.")


def check_uniform_extensions():
    from color import wire_edges
    from extractor import dyadic
    from pollock import graph, probes

    # Seventeen neutral two-vertex blocks append seventeen writable coordinates.
    blocks = (4, 3, 2, 2, 2) + (1,)*17
    zero, pairs, core_order = graph(blocks, 0)
    one, _, _ = graph(blocks, (1 << 30) - 1)
    paths = list(probes(blocks))
    variable = {frozenset(pair) for pair in pairs}
    require(len(zero) == 64 and core_order == 60 and len(pairs) == 30, "fixed budget")
    for rows in (zero, one):
        require(literal_triangles(rows) == 214, "constant decoded target 17")
    for (u, v), path in zip(pairs, paths):
        require((path[0], path[-1]) == (u, v), "port")
        require(is_path(zero, path) and is_path(one, path), "opposite controls")
        require(all(frozenset((i, j)) not in variable for i, j in zip(path, path[1:])),
                "spine validity on every orientation")

    terminals = (0, 0, 1, 2)
    edges = list(combinations(range(4), 2))
    settings = [terminals[u] != terminals[v] for u, v in edges]
    seen = set()
    for bits in product((0, 1), repeat=12):
        colors = list(terminals)
        tape = []
        for j, (u, v) in enumerate(edges):
            shared = terminals[u]
            other = [c for c in range(3) if c != shared]
            slots = []
            for bit in bits[2*j:2*j+2]:
                pair = (bit, 1-bit)
                first, _ = dyadic(pair)
                selected = pair[first]
                slots.extend((other[selected], other[1-selected]))
                tape.extend(pair)
            private = [shared, shared] + slots
            colors.extend(private)
            local = [shared, terminals[v]] + private
            require(all(local[a] != local[b] for a, b in wire_edges(settings[j])),
                    "valid extension on faithful unit contacts")
        require(sum(tape) == 12, "equal Bernoulli weight")
        seen.add(tuple(colors))
    require(len(seen) == 4096, "all color extensions on this terminal coloring")
    print("Target 17: 30 fixed 64-vertex probes; 4096 uniform geometric extensions.")


if __name__ == "__main__":
    check_lifts()
    check_portal_lift()
    check_mixed_target()
    check_uniform_extensions()
