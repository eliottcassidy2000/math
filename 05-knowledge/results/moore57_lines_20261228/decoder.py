"""Deterministic ONE.md decoder. All masks refer to exterior leaf indices."""
from collections import Counter
from itertools import combinations

H, Q, R = 53, 56, 4
U = [0, 21, -42, 14, -28, -18, -12, 24]
ORDER = [7, 6, 5, 1, 3, 2, 4]
PARENT = {6: 7, 5: 6, 1: 5, 3: 1, 2: 1, 4: 3}


class Rejected(Exception):
    """A necessary condition on an exterior failed."""


def need(ok, why):
    if not ok:
        raise Rejected(why)


def bits(mask):
    while mask:
        v = mask & -mask
        yield v.bit_length() - 1
        mask ^= v


def groups(h, q):
    return [((1 << q) - 1) << (q * i) for i in range(h)]


def graph(tables, h=H, q=Q):
    if set(tables) != set(combinations(range(h), 2)):
        raise ValueError("Supply one permutation per pair i < j.")
    branch = groups(h, q)
    lmat = [0] * (h * q)
    for (i, j), p in tables.items():
        if sorted(p) != list(range(q)):
            raise ValueError("Invalid matching permutation.")
        for a, b in enumerate(p):
            x, y = q * i + a, q * j + b
            lmat[x] |= 1 << y
            lmat[y] |= 1 << x
    missing = []
    for x, row in enumerate(lmat):
        seen = row | branch[x // q]
        for y in bits(row):
            need(seen & lmat[y] == 1 << x, "triangle or quadrilateral")
            seen |= lmat[y]
        missing.append(((1 << (h * q)) - 1) ^ seen)
    return lmat, missing


def deficit(line, lmat):
    covered = line
    for x in bits(line):
        covered |= lmat[x]
    return ((1 << len(lmat)) - 1) ^ covered


def split(mask, missing, size):
    """Split the union of up to three disjoint groups by induced codegrees."""
    left = mask
    while left:
        x = next(bits(left))
        near = missing[x] & mask
        part = 1 << x
        for y in bits(near):
            if (near & missing[y]).bit_count() >= 10:
                part |= 1 << y
        need(part.bit_count() == size and not part & ~left, "local separation")
        yield part
        left ^= part


def close(seed, missing, lmat=None):
    """Only omit lmat for the incidence-only controls in check_decoder.py."""
    owner = [[] for _ in missing]
    lines = set()
    todo = list(seed)
    while todo:
        a = todo.pop()
        if a in lines:
            continue
        need(a.bit_count() == H, "wrong line size")
        lines.add(a)
        for x in bits(a):
            neighbors = a ^ (1 << x)
            need(not neighbors & ~missing[x], "missing clique edge")
            need(all(a & b == 1 << x for b in owner[x]), "repeated edge")
            owner[x].append(a)
            need(len(owner[x]) <= R, "too many lines at a point")
            if len(owner[x]) == 2:
                remain = missing[x] & ~(owner[x][0] | owner[x][1])
                todo.extend(b | (1 << x) for b in split(remain, missing, H - 1))
        if lmat is not None:
            rest = deficit(a, lmat)
            need(rest.bit_count() == 3 * H, "internal deficit")
            todo.extend(split(rest, missing, H))
    return lines, {x for x, v in enumerate(owner) if len(v) == R}


def reading(pairs, missing):
    """Return the 2,968 residues and every line hit by a nonzero probe slot."""
    w = {x: (1 - 2 * t) * U[i] % 71 for i, pair in pairs.items()
         for t, x in enumerate(pair)}
    g = [0] * len(missing)
    for x, a in w.items():
        g[x] += R * a
        for y in bits(missing[x]):
            g[y] += a
    g = [v % 71 for v in g]
    masks = {}
    for x, v in enumerate(g):
        masks[v] = masks.get(v, 0) | (1 << x)
    # Any modal value needs >=11 occurrences. Bins smaller globally cannot win.
    bins = [(v, b) for v, b in masks.items() if b.bit_count() >= 11]
    stars = [dict() for _ in missing]
    for x, row in enumerate(missing):
        for y in bits(row >> (x + 1)):
            y += x + 1
            hood = (row & missing[y]) | (1 << x) | (1 << y)
            need(53 <= hood.bit_count() <= 59, "common-neighbor count")
            winners = [(n, v) for v, b in bins if (n := (b & hood).bit_count()) >= 11]
            need(winners, "missing plurality")
            n, v = max(winners)
            need(all(t == v or m + 2 <= n for m, t in winners), "plurality tie")
            if v:
                for a, b in ((x, y), (y, x)):
                    stars[a][v] = stars[a].get(v, 0) | (1 << b)
    lines = set()
    for x, by_value in enumerate(stars):
        for mask in by_value.values():
            need(mask.bit_count() % 52 == 0, "unbalanced tag")
            if mask.bit_count() == 52:
                lines.add(mask | (1 << x))
    for x in w:
        at = [a for a in lines if a >> x & 1]
        need(len(at) in (3, 4), "unrecovered incident lines")
        if len(at) == 3:
            other = missing[x] & ~(at[0] | at[1] | at[2])
            lines.add(other | (1 << x))
    return g, lines


def choose(lmat, missing):
    """Select an E7, using just the auxiliary 7,6 reading for node 5."""
    branch = groups(H, Q)
    pairs = {7: (0, 1)}
    used = {0}
    for node in ORDER[1:]:
        parent = PARENT[node]
        outside = set()
        if node == 5:
            _, initial = reading(pairs, missing)
            lines, full = close(initial, missing, lmat)
            if len(lines) < R * Q:
                outside = full
        forbidden = sum(1 << v for i, pair in pairs.items() if i != parent for v in pair)
        for b, mask in enumerate(branch):
            if b in used:
                continue
            pair = tuple((lmat[p] & mask).bit_length() - 1 for p in pairs[parent])
            if outside and pair[0] in outside:
                continue
            if any(lmat[v] & forbidden for v in pair):
                continue
            pairs[node] = pair
            used.add(b)
            break
        else:
            raise Rejected("no admissible extension of tree")
    return pairs


def finish(tables, lmat, missing, lines, h=H, q=Q, r=R):
    """Check the uncolored partition, then use C and P of COLOR.md."""
    lines = sorted(set(lines))
    need(len(lines) == q * r, "incomplete closure")
    remaining = missing[:]
    for a in lines:
        need(a.bit_count() == h, "wrong transversal size")
        for x in bits(a):
            edges = a ^ (1 << x)
            need(not edges & ~remaining[x], "nonedge or repeated edge")
            remaining[x] ^= edges
    need(not any(remaining), "incomplete partition")
    inside = []
    for a in lines:
        allowed = deficit(a, lmat)
        targets = {j for j, b in enumerate(lines) if not b & ~allowed}
        need(len(targets) == r - 1, "wrong internal degree")
        inside.append(targets)
    p = []
    for i, a in enumerate(lines):
        routes = Counter(inside[i])
        for j in inside[i]:
            routes.update(inside[j])
        coeff = [q * (i == j) + 1 - (a & b).bit_count() - routes[j]
                 for j, b in enumerate(lines)]
        need(set(coeff) <= {0, 1}, "nonbinary class matrix")
        p.append(tuple(j for j, c in enumerate(coeff) if c))
    classes = sorted(set(p))
    need(len(classes) == r and all(len(c) == q for c in classes)
         and all(i in p[i] for i in range(q * r)) and all(p[i] == c for c in classes for i in c), "class size")
    out = {k: list(v) for k, v in tables.items()}
    for i, cls in enumerate(classes, h):
        labels = [None] * (q * h)
        for t, j in enumerate(cls):
            for x in bits(lines[j]):
                labels[x] = t
        for b in range(h):
            out[b, i] = labels[q * b:q * (b + 1)]
        for j, other in enumerate(classes[:i - h], h):
            out[j, i] = [next((t for t, k in enumerate(cls) if k in inside[z]), -1)
                         for z in other]
    need(all(sorted(p) == list(range(q)) for p in out.values()), "bad table")
    _, gaps = graph(out, h + r, q)
    need(not any(gaps), "full short-route check")
    return out


def extend(tables):
    """Return all tables in new labels or raise Rejected on a failed exterior."""
    lmat, missing = graph(tables)
    pairs = choose(lmat, missing)
    _, seed = reading(pairs, missing)
    lines, _ = close(seed, missing, lmat)
    return finish(tables, lmat, missing, lines)
