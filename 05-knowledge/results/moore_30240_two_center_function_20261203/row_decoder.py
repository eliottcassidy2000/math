"""Complete a principal subtable of a Moore port dictionary, up to erased row names.

Input slots[(i,j)] are permutations (as tuples) for all ordered pairs of
retained row IDs, including identity diagonal. Row and column labels are
integers in range(q). A return value of None means the input has no extension
within the proved range. A requested erasure count outside the range raises
ValueError. The full output uses the same ordered-slot representation.
"""
from itertools import combinations


def indices(bits):
    while bits:
        first = bits & -bits
        yield first.bit_length() - 1
        bits ^= first


def column_partitions(q, old, k, absent, demand, c):
    """Find covers from clique seeds that include every genuine footprint."""
    eligible = [x for x in absent if c in absent[x]]
    if len(eligible) != k * len(old):
        return []
    mask = sum(1 << x for x in eligible)
    rows = [mask & (((1 << q) - 1) << (i * q)) for i in old]
    if any(bits.bit_count() != k for bits in rows):
        return []
    # One contact from each of k-1 chosen rows excludes every vertex outside
    # a genuine footprint. Mixed seeds are accepted only if their closure is
    # a full verified transversal clique. There are at most k**(k-1) seeds.
    cliques = set()

    def extend(depth, pool):
        if depth == k - 1:
            if pool.bit_count() == len(old) and all((pool & row).bit_count() == 1 for row in rows):
                if all((pool & demand[x]).bit_count() == len(old) - 1 for x in indices(pool)):
                    cliques.add(pool)
            return
        for x in indices(rows[depth] & pool):
            extend(depth + 1, pool & (demand[x] | (1 << x)))

    extend(0, mask)
    through = {x: [group for group in cliques if (group >> x) & 1] for x in eligible}
    domains = []

    def covers(remaining, selected):
        if len(domains) >= 2:
            return
        if not remaining:
            domains.append(tuple(selected))
            return
        x = next(indices(remaining))
        for group in through[x]:
            if group & remaining == group:
                covers(remaining ^ group, selected + [group])

    covers(mask, [])
    return domains


def boundary_footprints(q, old, k, absent, demand):
    """The equality-case packing theorem forces a unique cover in every column."""
    footprints = []
    for c in range(q):
        covers = column_partitions(q, old, k, absent, demand, c)
        if len(covers) != 1:
            return None
        footprints.extend((c, group) for group in covers[0])
    return footprints


def complete_rows(q, retained, slots):
    old = tuple(sorted(retained))
    alphabet = tuple(range(q))
    symbols = set(alphabet)
    if q == 2 and not old and not slots:
        return {(i, j): tuple(a ^ i ^ j for a in alphabet) for i in alphabet for j in alphabet}
    if not old or len(set(old)) != len(old) or not set(old) <= symbols:
        raise ValueError("retained rows must be distinct labels in range(q)")
    hidden = sorted(symbols - set(old))
    k = len(hidden)
    boundary = (q, k) == (56, 8)
    if k > 2 and not boundary and (q <= k * (k - 1) + 2 or q <= 2 * (k + 1)):
        raise ValueError("outside the common-neighbour recovery range")
    if set(slots) != {(i, j) for i in old for j in old}:
        raise ValueError("supply every ordered slot in the principal subtable")
    table = {key: tuple(p) for key, p in slots.items()}
    for (i, j), p in table.items():
        if len(p) != q or set(p) != symbols or (i == j and p != alphabet):
            return None
    for (i, j), p in table.items():
        if any(table[j, i][b] != a for a, b in enumerate(p)):
            return None

    def validate():
        for i in alphabet:
            for a in alphabet:
                if len({table[i, j][a] for j in alphabet}) != q:
                    return None
                for j in alphabet:
                    p = table[i, j]
                    if table[j, i][p[a]] != a:
                        return None
                    if i != j and {table[h, j][table[i, h][a]] for h in alphabet if h != j} != symbols - {a}:
                        return None
        return table

    if not hidden:
        return validate()
    cells = [(i, a) for i in old for a in alphabet]
    missing, adjacent = {}, {}
    for i, a in cells:
        x = i * q + a
        missing[x] = sorted(symbols - {table[i, j][a] for j in old})
        if len(missing[x]) != k:
            return None
        adjacent[x] = sum(1 << (j * q + table[i, j][a]) for j in old if j != i)
    if k == 1:
        h = hidden[0]
        for i in old:
            p = tuple(missing[i * q + a][0] for a in alphabet)
            if len(set(p)) != q:
                return None
            table[i, h], table[h, i] = p, tuple(p.index(a) for a in alphabet)
        table[h, h] = alphabet
        return validate()

    demand = dict.fromkeys(missing, 0)
    for x, y in combinations(missing, 2):
        value = (x // q != y // q and x % q != y % q) - ((adjacent[x] >> y) & 1) - (adjacent[x] & adjacent[y]).bit_count()
        if value not in (0, 1):
            return None
        if value:
            demand[x] |= 1 << y
            demand[y] |= 1 << x
    if k == 2:
        relations = {x: {} for x in missing}
        for x, y in combinations(missing, 2):
            common = set(missing[x]) & set(missing[y])
            required = (demand[x] >> y) & 1
            if not common:
                if required:
                    return None
                continue
            if len(common) == 2 and required:
                return None
            c = min(common)
            delta = missing[x].index(c) ^ missing[y].index(c) ^ (1 - required)
            relations[x][y] = relations[y][x] = delta
        first = min(missing)
        orientation = {first: 0}
        stack = [first]
        while stack:
            x = stack.pop()
            for y, delta in relations[x].items():
                bit = orientation[x] ^ delta
                if y in orientation:
                    if bit != orientation[y]:
                        return None
                else:
                    orientation[y] = bit
                    stack.append(y)
        if len(orientation) != len(missing):
            return None
        for i in old:
            for j, h in enumerate(hidden):
                p = tuple(missing[i * q + a][orientation[i * q + a] ^ j] for a in alphabet)
                if len(set(p)) != q:
                    return None
                table[i, h], table[h, i] = p, tuple(p.index(a) for a in alphabet)
        for h in hidden:
            table[h, h] = alphabet
            other = next(j for j in hidden if j != h)
            unused = [symbols - {a} - {table[h, i][a] for i in old} for a in alphabet]
            if any(len(row) != 1 for row in unused):
                return None
            table[h, other] = tuple(next(iter(row)) for row in unused)
        return validate()

    if boundary:
        footprints = boundary_footprints(q, old, k, missing, demand)
        if footprints is None:
            return None
    else:
        footprints = []
        for c in alphabet:
            eligible = [x for x, absent in missing.items() if c in absent]
            mask = sum(1 << x for x in eligible)
            unseen = set(eligible)
            classes = 0
            while unseen:
                x = min(unseen)
                group = {x} | {y for y in indices(mask & demand[x])
                               if (mask & demand[x] & demand[y]).bit_count() > k * (k - 2)}
                if len(group) != q - k or not group <= unseen or len({y // q for y in group}) != q - k:
                    return None
                footprints.append((c, sum(1 << y for y in group)))
                unseen -= group
                classes += 1
            if classes != k:
                return None
    if fill_from_footprints(q, old, hidden, adjacent, footprints, table) is None:
        return None
    return validate()


def fill_from_footprints(q, old, hidden, adjacent, footprints, table):
    """Fill erased slots from their recovered surviving neighborhoods, in place."""
    alphabet = tuple(range(q))
    k = len(hidden)
    cells = [(i, a) for i in old for a in alphabet]
    # Append anonymous erased vertices beyond the full grid label interval.
    base = q * q
    for u, (_, footprint) in enumerate(footprints, base):
        adjacent[u] = footprint
        for x in indices(footprint):
            adjacent[x] |= 1 << u
    for u, (_, footprint) in enumerate(footprints, base):
        touched = 0
        for x in indices(footprint):
            touched |= adjacent[x]
        for v in range(u + 1, base + len(footprints)):
            if not touched & footprints[v - base][1]:
                adjacent[u] |= 1 << v
                adjacent[v] |= 1 << u
    groups = []
    unseen = set(range(base, base + len(footprints)))
    while unseen:
        u = min(unseen)
        c = footprints[u - base][0]
        group = {u} | {v for v in unseen if footprints[v - base][0] != c
                       and not (adjacent[u] >> v) & 1 and not (adjacent[u] & adjacent[v])}
        if len(group) != q or len({footprints[v - base][0] for v in group}) != q:
            return None
        groups.append(group)
        unseen -= group
    if len(groups) != k:
        return None
    vertex = {(i, a): i * q + a for i, a in cells}
    for h, group in zip(hidden, groups):
        for v in group:
            vertex[h, footprints[v - base][0]] = v
    for i in alphabet:
        for j in alphabet:
            if i == j:
                table[i, i] = alphabet
            elif (i, j) not in table:
                p = []
                for a in alphabet:
                    values = [b for b in alphabet if (adjacent[vertex[i, a]] >> vertex[j, b]) & 1]
                    if len(values) != 1:
                        return None
                    p.append(values[0])
                table[i, j] = tuple(p)
    return table
