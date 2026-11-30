"""Independent row-based replay of 23→161, the rooted gate, and the descent obstruction."""
from collections import Counter, deque
from functools import lru_cache
from itertools import combinations, permutations, product

S = (14, 60, 56, 48, 33, 1)
EXCEPTION = (510, 508, 504, 368, 992, 448, 384, 8, 128, 495)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def induced(rows, labels):
    return tuple(sum(1 << j for j, v in enumerate(labels) if rows[u] & (1 << v))
                 for u in labels)


def delete(rows, i):
    return induced(rows, [u for u in range(len(rows)) if u != i])


def flip(rows, i, j):
    result = list(rows)
    result[i] ^= 1 << j
    result[j] ^= 1 << i
    return tuple(result)


def append(rows, out):
    n = len(rows)
    return tuple(v if out & (1 << i) else v | (1 << n) for i, v in enumerate(rows)) + (out,)


@lru_cache(maxsize=4096)
def height(rows):
    n = len(rows)
    full = (1 << n)-1

    @lru_cache(None)
    def paths(last, remaining):
        if not remaining:
            return 1
        count = 0
        available = rows[last] & remaining
        while available:
            bit = available & -available
            available -= bit
            count += paths(bit.bit_length()-1, remaining ^ bit)
        return count

    return sum(paths(i, full ^ (1 << i)) for i in range(n)) if n else 1


def path_statistics(rows):
    n = len(rows)
    full = (1 << n)-1
    total = [0]*(full+1)
    total[0] = 1
    seen = [[] for _ in rows]

    def visit(first, last, used):
        total[used] += 1
        seen[first].append((last, used))
        available = rows[last] & (full ^ used)
        while available:
            bit = available & -available
            available -= bit
            visit(first, bit.bit_length()-1, used | bit)

    for first in range(n):
        visit(first, first, 1 << first)
    return total, seen


def extension_counts(rows):
    """Count each old even-order path with its complementary height and use the apex cut."""
    total, seen = path_statistics(rows)
    n = len(rows)
    full = (1 << n)-1
    weights = [[0]*n for _ in rows]
    for i, paths in enumerate(seen):
        for j, used in paths:
            if used.bit_count() % 2 == 0:
                weights[i][j] += total[full ^ used]
    return [total[full] + 2*sum(weights[i][j] for i in range(n) if out & (1 << i)
                                for j in range(n) if not out & (1 << j))
            for out in range(full+1)]


def rooted(rows, root):
    total, seen = path_statistics(rows)
    counts = [0, 0]
    for _, subset in seen[root]:
        counts[subset.bit_count() % 2] += total[len(total)-1-subset]
    return tuple(counts)


def six_core(mask):
    rows = [0]*6
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        if mask & (1 << k):
            rows[i] |= 1 << j
        else:
            rows[j] |= 1 << i
    return tuple(rows)


def pad(rows, left, right):
    result = rows
    for _ in range(left):
        result = append(result, (1 << len(result))-1)
    for _ in range(right):
        result = append(result, 0)
    n = len(rows)
    # Old sources were appended as labels n,...,n+left-1, in reverse dominance order.
    order = list(reversed(range(n, n+left))) + list(range(n)) + list(range(n+left, len(result)))
    return induced(result, order)


def is_strong(rows):
    full = (1 << len(rows))-1
    for i in range(len(rows)):
        todo = 1 << i
        reached = 0
        while todo:
            v = todo & -todo
            reached |= v
            todo = (todo | rows[v.bit_length()-1]) & (full ^ reached)
        if reached != full:
            return False
    return True


def distances():
    require(height(S) == 23 and max(extension_counts(S)) == 151, 'named seed and extensions')
    require(all(height(flip(S, i, j)) < 161 for i, j in combinations(range(6), 2)),
            'all seed flips')
    counts = []
    for mask in (24, 28, 81, 147):
        base = six_core(mask)
        hits = sum(extension_counts(append(base, out)).count(161) for out in range(64))
        counts.append(hits)
    require(counts == [14, 14, 16, 16], 'two-add patterns for all bare cores')
    histories = {}
    visit = extension_counts(S)
    for out in range(64):
        second = [m for m, h in enumerate(extension_counts(append(S, out))) if h == 161]
        if second:
            histories[out] = (visit[out], second)
    require(sum(len(b) for _, b in histories.values()) == 14 and
            min(h for h, _ in histories.values()) == 37, 'optimal named routes')
    print('Ordered two-add routes from S (first mask: (intermediate height, second masks))',
          histories)
    for first, second, h in ((32, 56, 39), (61, 12, 37)):
        t = append(S, first)
        require(height(t) == h and height(append(t, second)) == 161, 'independent path DP')
    active, raw = [], Counter()
    for padding in range(4):
        for left in range(padding+1):
            for core in (24, 28, 81, 147):
                rows = pad(six_core(core), left, padding-left)
                for out, h in enumerate(extension_counts(rows)):
                    if h == 161:
                        raw[padding] += 1
                        t = append(rows, out)
                        require(height(t) == h, 'direct height on all one-add witnesses')
                        if is_strong(t):
                            active.append((core, left, padding-left, out))
    require([raw[j] for j in range(4)] == [0, 0, 2, 4], 'all heights in finite reduction')
    require(sorted(active) == [(24, 2, 0, 189), (28, 0, 2, 68)], 'active interfaces')
    require(height(append(pad(S, 0, 2), 80)) == 161, 'named padded witness')
    require(rooted(S, 4) == (13, 20), 'rooted balance at 23')
    for rows in [S, (0,), (2, 0), (2, 4, 1), append(S, 30), append(S, 26)]:
        h = height(rows)
        hits = []
        for r in range(len(rows)):
            e, o = rooted(rows, r)
            out = (1 << r) | (1 << len(rows))
            extended = height(append(pad(rows, 0, 2), out))
            require(extended == 3*h+4*e+2*o, 'rooted gate formula')
            if extended == 7*h:
                hits.append(r)
        if rows == S:
            require(hits == [4], 'unique marked seed vertex')
        if h in (105, 109):
            require(not hits, 'root gate fails on both old flip boards')
    print('Exactly two active one-add interfaces; rooted gate and negative controls replayed.')


def canonical(rows):
    """Canonical labelling by complete permutations within stable color-refinement cells."""
    n = len(rows)
    colors = tuple(x.bit_count() for x in rows)
    while True:
        classes = sorted(set(colors))
        cells = [sum(1 << j for j in range(n) if colors[j] == c) for c in classes]
        keys = [(colors[u], tuple((rows[u] & block).bit_count() for block in cells))
                for u in range(n)]
        ordered = sorted(set(keys))
        new_colors = tuple(ordered.index(k) for k in keys)
        if len(ordered) == len(classes):
            break
        colors = new_colors
    groups = [permutations(j for j in range(n) if new_colors[j] == c) for c in range(len(ordered))]
    return min(induced(rows, sum(order, ())) for order in product(*groups))


def downhill():
    r = EXCEPTION
    require(height(r) == 161 and is_strong(r), 'exception start')
    all_induced, _ = path_statistics(r)
    require(23 not in all_induced, 'deletion barrier')
    require([height(delete(r, v)) for v in range(10)] == [89,89,89,9,9,89,89,17,89,17],
            'exception deletion deck')
    t = delete(r, 9)
    require(height(t) == 17 and height(flip(t, 3, 8)) == 23, 'two moves with one rise')
    t = delete(r, 0)
    u = flip(t, 1, 4)
    require([height(t), height(u), height(delete(u, 6))] == [89, 147, 23],
            'return bounded inside [23,161]')
    queue = deque([r])
    seen = {canonical(r)}
    eligible = set()
    while queue:
        t = queue.popleft()
        h, n = height(t), len(t)
        eligible.add(h)
        children = ([delete(t, i) for i in range(n)] +
                    [flip(t, i, j) for i, j in combinations(range(n), 2)])
        for u in children:
            if 23 <= height(u) <= h:
                key = canonical(u)
                if key not in seen:
                    seen.add(key)
                    queue.append(u)
    require(len(seen) == 317 and min(eligible) == 25, 'complete weak downhill closure')
    print('Weakly decreasing closure above the target:', len(seen), 'classes, heights', sorted(eligible))


if __name__ == '__main__':
    distances()
    downhill()
