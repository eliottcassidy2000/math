"""Find a seven-label exception on one normalized Latin board, see ISOLATION.md."""
from itertools import combinations


def solve(rows):
    """A normalized generator of the kernel, or None if trivial."""
    pivots = {}
    for p in rows:
        for i in range(1, 56):
            v = [0]*56
            v[p[i]] += 1
            v[i] -= 1
            v[p[0]] -= 1
            v[0] = 0
            sparse = {j: x % 7 for j, x in enumerate(v) if x % 7}
            while sparse:
                j = min(sparse)
                s = sparse[j]
                if j not in pivots:
                    inv = pow(s, -1, 7)
                    pivots[j] = {a: z*inv % 7 for a, z in sparse.items()}
                    if len(pivots) == 55:
                        return None
                    break
                for a, z in pivots[j].items():
                    w = (sparse.get(a, 0) - s*z) % 7
                    if w:
                        sparse[a] = w
                    else:
                        sparse.pop(a, None)
    assert len(pivots) == 54
    f = [0]*56
    free, = set(range(1, 56)) - set(pivots)
    f[free] = 1
    for i in sorted(pivots, reverse=True):
        f[i] = -sum(f[a]*v for a, v in pivots[i].items() if a != i) % 7
    return f


def exceptional(rows):
    """Rows 0..54, with the identity omitted. Return f and the bad row indices.

    On a general Latin board the number of exceptions may be less than four.
    Such a board itself then rules out completion in this normalized model.
    """
    if len(rows) != 55 or any(sorted(p) != list(range(56)) for p in rows):
        raise ValueError("expected 55 permutations")
    if any(len(set(col) | {i}) != 56 for i, col in enumerate(zip(*rows))):
        raise ValueError("rows together with identity must be Latin")
    for groups in combinations(range(9), 5):
        f = solve(p for j, p in enumerate(rows) if j % 9 in groups)
        if f is None:
            continue
        bad = [j for j, p in enumerate(rows)
               if any((f[y]-f[x]-f[p[0]]) % 7 for x, y in enumerate(p))]
        if len(bad) <= 4:
            return f, bad
    return None


def inverse_returns(rows):
    color = {(i, j): d for d, p in enumerate(rows) for i, j in enumerate(p)}
    c = [[0]*55 for _ in rows]
    for (i, j), d in color.items():
        c[d][color[j, i]] += 1
    return c
