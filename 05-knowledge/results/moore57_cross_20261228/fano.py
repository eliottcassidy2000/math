"""Decode the 21 quartets of FANO.md. No proposed graph is used during decoding."""
from itertools import product, permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore57_exact_20261227"))
from decode import recover


def require(ok, why):
    if not ok:
        raise ValueError(why)


def schedule(n=7):
    """A,B,C are branches 0,1,2. Selected branches are consecutive from 3."""
    if n == 4:
        return [tuple(3 + 4*i + j for i, j in product(range(4), repeat=2)
                      if (i, j, (i+j) % 4)[r] == t)
                for r in range(3) for t in range(4)]
    require(n == 7, "unknown schedule")
    shifts = (0, 1, 2, 4)
    return [tuple(3 + 4*((j-r*t) % n) + k for k, t in enumerate(shifts))
            for r in range(3) for j in range(n)]


def dictionary(charts, y):
    """Map residue columns to the two branch names. None represents absence."""
    labels = sorted(set().union(*charts) - {y})
    rows = [i for i, c in enumerate(charts) if y not in c]
    cols = {x: tuple(int(x in charts[i]) for i in rows) for x in [None]+labels}
    ans = {(0,)*len(rows): (None, None)}
    for d, e in permutations(cols, 2):
        code = tuple((u-v) % 71 for u, v in zip(cols[d], cols[e]))
        require(code not in ans, "ambiguous signed schedule")
        ans[code] = d, e
    return rows, ans


def observations(f, g, charts, y, a, size):
    """Return the 55 comparisons per visible chart at slot a in branch y."""
    data = {}
    for i, chart in enumerate(charts):
        if y in chart:
            continue
        row = [0]*size
        for d in chart:
            row[f[d, y][a]] += 1
            row[g[d, y][a]] -= 1
        data[i] = [(v-row[0]) % 71 for v in row[1:]]
    return data


def row_pairs(data, decoder, labels, size):
    rows, lookup = decoder
    require(set(data) == set(rows), "wrong set of charts for row")
    restored = []
    for i in rows:
        dif = data[i]
        require(len(dif) == size-1, "wrong number of comparisons")
        b = -sum(dif) * pow(size, -1, 71) % 71
        restored.append([b] + [(z+b) % 71 for z in dif])
    f, g = {}, {}
    for a, col in enumerate(zip(*restored)):
        require(col in lookup, "invalid signed column")
        for side, d in zip((f, g), lookup[col]):
            if d is not None:
                require(d not in side, "two destinations for one branch")
                side[d] = a
    require(set(f) == set(g) == labels, "missing destination")
    return f, g


def inverse(p):
    require(sorted(p) == list(range(len(p))), "not a permutation")
    out = [0]*len(p)
    for i, j in enumerate(p):
        out[j] = i
    return out


def after(p, q):
    return [p[a] for a in q]


def full_stars(f, g, selected, degree=57):
    """Decode F_d and G_d indexed by (d,Y) to all incident tables."""
    v = range(degree)
    slots = list(range(degree-1))
    selected = sorted(selected)
    require(len(selected) >= 2, "two marked branches needed")
    sigma = {d: after(g[d, 1], inverse(f[d, 1])) for d in selected}
    tables = {}
    for d in selected:
        e = next(z for z in selected if z != d)
        paths = [slots, after(inverse(sigma[e]), sigma[d])]
        paths.extend(after(f[e, y], inverse(f[d, y])) for y in v if y not in (0, 2, d, e))
        direct = []
        for col in zip(*paths):
            unused = set(slots) - set(col)
            require(len(unused) == 1, "nonunique direct route")
            direct.append(unused.pop())
        alpha = after(inverse(direct), f[e, d])
        inv = inverse(alpha)
        for y in v:
            if y == d:
                continue
            if y == 0:
                p = inv
            elif y == 2:
                p = after(inv, inverse(sigma[d]))
            else:
                p = after(inv, f[d, y])
                require(after(sigma[d], f[d, y]) == g[d, y], "two projections disagree")
            rev = inverse(p)
            key, value = ((y, d), p) if y < d else ((d, y), rev)
            require(tables.setdefault(key, value) == value, "reciprocity error")
    return tables


def projections(tables, selected, degree=57):
    """Read F,G through the selected branches. Only incident tables needed."""
    def route(i, j):
        return tables[i, j] if i < j else inverse(tables[j, i])
    return tuple({(d, y): after(route(d, a), route(y, d))
                  for d in selected for y in range(degree) if y not in (0, 2, d)}
                 for a in (0, 2))


def decode(data):
    """data[y,a][i] is the list of 55 signed differences at one visible row.

    y ranges over branches other than 0,2, a over slots 0..55, and i indexes
    schedule() skipping charts deleting y. Inputs must be integer residues.
    Returns all 1596 tables. Raises ValueError for invalid comparison data.
    """
    charts = schedule()
    marked = set().union(*charts)
    f, g = {}, {}
    visible = set(range(57)) - {0, 2}
    require(set(data) == {(y, a) for y in visible for a in range(56)}, "wrong rows")
    for y in visible:
        lookup = dictionary(charts, y)
        for a in range(56):
            left, right = row_pairs(data[y, a], lookup, marked - {y}, 56)
            for d in left:
                f.setdefault((d, y), []).append(left[d])
                g.setdefault((d, y), []).append(right[d])
    stars = full_stars(f, g, marked)
    result = recover(57, stars)
    require(result.status == "complete", "failed full short-route test")
    out = result.tables
    require(out[0, 1] == out[1, 2] == list(range(56)), "wrong center gauge")
    require(projections(out, marked) == (f, g), "projection mismatch")
    for (y, a), obs in data.items():
        replay = observations(f, g, charts, y, a, 56)
        require(all([z % 71 for z in obs[i]] == replay[i] for i in replay), "failed replay")
    return out
