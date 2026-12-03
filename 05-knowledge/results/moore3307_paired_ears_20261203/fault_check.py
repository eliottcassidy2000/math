"""Construct spanning cycles and prescribed-end paths after erasures in the actual host."""
from collections import Counter
from itertools import combinations
from random import Random

from recursive_check import BRANCHES, ROOT, WIDTH, branch, edge, slot

ANCHOR = 0
ROWS = list(range(1, BRANCHES))
COLUMNS = list(range(BRANCHES, BRANCHES + WIDTH))
GRID = list(range(COLUMNS[-1] + 1, ROOT))
PORTS = {row: [x for x in GRID if branch(x) == row] for row in ROWS}
PORTS.update({column: [x for x in GRID if slot(x) == slot(column)] for column in COLUMNS})


def assign_ports(requested, available):
    """Distinct physical leaves for all requested incidences, by augmenting paths."""
    options = {spoke: [x for x in PORTS[spoke] if x in available] for spoke in set(requested)}
    assignment = {}
    def augment(i, tried):
        for x in options[requested[i]]:
            if x in tried:
                continue
            tried.add(x)
            if x not in assignment or augment(assignment[x], tried):
                assignment[x] = i
                return True
        return False
    for i in sorted(range(len(requested)), key=lambda k: len(options[requested[k]])):
        assert augment(i, set()), ("could not supply a grid port", requested[i])
    ports = [None] * len(requested)
    for x, i in assignment.items():
        ports[i] = x
    return ports


def close_blocks(blocks):
    """All chains start and end on the grid; join different rows and columns."""
    n = len(blocks)
    entry = [block[0] for block in blocks]
    exit_site = [block[-1] for block in blocks]
    assert len(set(entry)) == n and len(set(exit_site)) == n
    def link(i, j):
        a, b = exit_site[i], entry[j]
        return branch(a) != branch(b) and slot(a) != slot(b)
    unused = set(range(1, n))
    path = [0]
    while unused:
        nxt = next((u for u in unused if link(path[-1], u)), None)
        if nxt is None:
            break
        path.append(nxt)
        unused.remove(nxt)
    first = next(i for i, u in enumerate(path) if link(path[-1], u))
    cycle = path[first:]
    unused.update(path[:first])
    assert len(cycle) > 228
    for u in sorted(unused):
        k = next(i for i, w in enumerate(cycle)
                 if link(w, u) and link(u, cycle[(i+1) % len(cycle)]))
        cycle.insert(k+1, u)
    return [v for k in cycle for v in blocks[k]]


def construct(deleted, endpoints=None):
    """Return a checked undirected Hamilton cycle or a Hamilton path from s to t."""
    deleted = set(deleted)
    ends = set(endpoints or ())
    assert not deleted & ends
    assert len(deleted) <= (55 if not ends else 54)
    assert not ends or len(ends) == 2
    rows = [h for h in ROWS if h not in deleted]
    cols = [h for h in COLUMNS if h not in deleted]
    grid = set(GRID) - deleted
    available = grid - ends
    def select(spokes, number):
        # Use nonterminal spokes first, and use a grid-deficient line at a center.
        return sorted(spokes, key=lambda v: (v in ends, sum(x in available for x in PORTS[v]), v))[:number]
    chains = []
    if ends and set(cols) == ends:
        # Both surviving columns are terminals. Use the root edge instead of
        # combining both prescribed ends into a short path through the anchor.
        assert len(cols) == 2 and not ({ROOT, ANCHOR} & deleted)
        chains.append([cols[0], ANCHOR, ROOT, select(rows, 1)[0]])
    elif not ends and ROOT not in deleted and ANCHOR not in deleted:
        chains.append(select(rows, 1) + [ROOT, ANCHOR] + select(cols, 1))
    else:
        for center, spokes in ((ROOT, rows), (ANCHOR, cols)):
            if center in deleted:
                continue
            chosen = select(spokes, 1 if center in ends else 2)
            if center in ends:
                chains.append([center, chosen[0]])
            else:
                chains.append([chosen[0], center, chosen[1]])
    covered = {v for chain in chains for v in chain}
    chains.extend([v] for v in rows + cols if v not in covered)

    # A separate spoke needing two ports can instead consume a terminal grid
    # neighbor. A completely exhausted row has already been joined to the root.
    for chain in chains:
        boundaries = []
        if chain[0] not in ends or len(chain) == 1:
            boundaries.append(chain[0])
        if chain[-1] not in ends:
            boundaries.append(chain[-1])
        for v, need in Counter(boundaries).items():
            if sum(x in available for x in PORTS[v]) >= need:
                continue
            terminal = next(x for x in PORTS[v] if x in ends)
            if chain[0] == v:
                chain.insert(0, terminal)
            else:
                assert chain[-1] == v
                chain.append(terminal)

    requested = []
    recipes = []
    for chain in chains:
        left = right = None
        if chain[0] not in ends or len(chain) == 1:
            left = len(requested)
            requested.append(chain[0])
        if chain[-1] not in ends:
            right = len(requested)
            requested.append(chain[-1])
        recipes.append((chain, left, right))
    ports = assign_ports(requested, available)
    blocks = []
    for chain, left, right in recipes:
        block = ([] if left is None else [ports[left]]) + chain
        if right is not None:
            block.append(ports[right])
        blocks.append(block)
    absorbed = {x for chain in chains for x in chain if x in grid}
    blocks.extend([x] for x in sorted(grid - set(ports) - absorbed))

    if ends:
        start, finish = endpoints
        starts_at = next(i for i, b in enumerate(blocks) if start in (b[0], b[-1]))
        ends_at = next(i for i, b in enumerate(blocks) if finish in (b[0], b[-1]))
        assert starts_at != ends_at
        prefix, suffix = blocks[starts_at], blocks[ends_at]
        if prefix[0] != start:
            prefix = prefix[::-1]
        if suffix[-1] != finish:
            suffix = suffix[::-1]
        blocks = [b for i, b in enumerate(blocks) if i not in (starts_at, ends_at)]
        blocks.append(suffix + prefix)  # Virtual finish-to-start edge.
    result = close_blocks(blocks)
    if ends:
        i = result.index(start)
        result = result[i:] + result[:i]
        assert result[0] == start and result[-1] == finish
    assert set(result) == set(range(ROOT + 1)) - deleted
    assert len(set(result)) == len(result)
    assert all(edge(x, y) for x, y in zip(result, result[1:]))
    assert ends or edge(result[-1], result[0])
    return result


def controls():
    cases = Counter()
    def check(erased, endpoints=None, group="cycle"):
        construct(erased, endpoints)
        cases[group] += 1
    check([])
    for h in ROWS:
        check(PORTS[h][1:])
    for h in (COLUMNS[0], COLUMNS[-1]):
        check(PORTS[h][2:])
    for side in (ROWS, COLUMNS):
        for centers in ([], [ANCHOR], [ROOT], [ANCHOR, ROOT]):
            check(centers + side[:55 - len(centers)])
    # Terminal types, including two terminals from the same narrow row or column.
    exemplars = [ROOT, ANCHOR, ROWS[0], ROWS[1], COLUMNS[0], COLUMNS[1],
                 PORTS[ROWS[0]][0], PORTS[ROWS[0]][1], PORTS[ROWS[1]][0]]
    patterns = [PORTS[ROWS[0]], PORTS[COLUMNS[0]], ROWS, COLUMNS]
    for s, t in combinations(exemplars, 2):
        for source in patterns:
            erased = [v for v in source if v not in (s, t)][:54]
            check(erased, (s, t), "prescribed")
    for row in ROWS:
        leaves = PORTS[row]
        check(leaves[2:], (leaves[0], leaves[1]), "prescribed")
        check([ROOT] + leaves[3:], (leaves[0], leaves[1]), "prescribed")
    for col in (COLUMNS[0], COLUMNS[-1]):
        leaves = PORTS[col]
        check(leaves[3:], (leaves[0], leaves[1]), "prescribed")
    check(COLUMNS[2:], (COLUMNS[0], COLUMNS[1]), "prescribed")
    check(ROWS[3:], (ROWS[0], ROWS[1]), "prescribed")
    rng = Random(3307)
    universe = list(range(ROOT + 1))
    for _ in range(20):
        erased = rng.sample(universe, 55)
        check(erased)
        ends = tuple(rng.sample(sorted(set(universe) - set(erased)), 2))
        check(erased[:54], ends, "prescribed")
    assert all(x in PORTS[1] or x == ROOT for x in universe if edge(1, x))
    print("Verified full physical spanning words:", dict(cases))
    print("Erasing 56 row leaves leaves a vertex of degree one.")
    print("Erasing 55 row leaves forces a 3-vertex path between the root and the last row leaf",
          "if both are prescribed ends.")


if __name__ == "__main__":
    controls()
