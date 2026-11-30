"""Exact controls for the rooted binary family and the one-hole multiplier."""
from functools import lru_cache
from itertools import permutations

SEED = (14, 60, 56, 48, 33, 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def is_path(rows, path):
    return all(rows[u] & (1 << v) for u, v in zip(path, path[1:]))


def height(rows):
    @lru_cache(maxsize=None)
    def extend(v, remaining):
        if not remaining:
            return 1
        children = rows[v] & remaining
        total = 0
        while children:
            step = children & -children
            children -= step
            total += extend(step.bit_length()-1, remaining ^ step)
        return total

    full = (1 << len(rows)) - 1
    answer = sum(extend(v, full ^ (1 << v)) for v in range(len(rows)))
    extend.cache_clear()
    return answer


def rooted_family(h):
    if h == 23:
        return SEED
    require(h >= 24, 'height below the seed')
    return attach_chain(h-24, 0, 1)


def attach_chain(digits, entry, exit_to):
    terminal = 6 + digits.bit_length()
    rows = list(SEED) + [0] * (terminal-5)
    rows[entry] |= sum(1 << v for v in range(6, terminal+1))
    for i in range(6, terminal):
        rows[i] = sum(1 << j for j in range(i+1, terminal))
        if digits & (1 << (i-6)):
            rows[i] |= 1 << terminal
    rows[terminal] = 1 << exit_to
    return tuple(rows)


def induced(rows, sites):
    return tuple(sum(1 << j for j, v in enumerate(sites) if rows[u] & (1 << v))
                 for u in sites)


def det_at(rows, z):
    """Fraction-free elimination of I - zA, with exact divisions and row pivots."""
    n = len(rows)
    a = [[int(i == j) - z * ((row >> j) & 1) for j in range(n)]
         for i, row in enumerate(rows)]
    prev, sign = 1, 1
    for k in range(n-1):
        pivot_row = next((i for i in range(k, n) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign *= -1
        for i in range(k+1, n):
            for j in range(k+1, n):
                num = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                require(num % prev == 0, 'Bareiss divisibility')
                a[i][j] = num // prev
        prev = a[k][k]
    return sign * a[-1][-1]


def verify_family():
    paths = [p for p in permutations(range(6)) if is_path(SEED, p)]
    counts = (len(paths), sum((0,1) in zip(p, p[1:]) for p in paths),
              sum(p[0] == 1 for p in paths), sum(p[-1] == 0 for p in paths),
              sum((p[0],p[-1]) == (1,0) for p in paths))
    require(counts == (23,13,10,1,1), 'rooted path counts')
    values = [*range(23, 66), 105, 109, 161, 735, 763, 1023, 1024, 1025]
    for h in values:
        rows = rooted_family(h)
        require(height(rows) == h, 'direct Hamiltonian enumeration')
        if h == 23:
            continue
        n, digits = len(rows), h-24
        reduced = induced(rows, [i for i in range(n) if i != 6])
        next_h = 23 if h == 24 else 24 + digits // 2
        require(reduced == rooted_family(next_h), 'deleting the low digit')
        for z in (-1, 0, 1, 2, 3):
            base = 1-z*((1+z)**3-1)*((1+z)**2-1)
            old_paths = z*z*(1+z)**2*(2+z)
            kernel = 1+sum(z*(1+z)**i for i in range(digits.bit_length()) if digits >> i & 1)
            require(det_at(rows,z) == base-z*z*old_paths*kernel, 'return determinant')
        require(det_at(rows,1) == 256-12*h, 'height at z=1')

        w = n-1
        for v in range(2, 6):
            require(not(rows[v] & (1 << w) or rows[w] & (1 << v)), 'missing pair')
            start_at_v = next(p for p in paths if p[0] == v)
            onward = tuple(range(6,w+1)) + start_at_v
            backward = (v,w) + tuple(a for a in range(1,6) if a != v) + (0,) + tuple(range(6,w))
            for arc, order in (((w,v),onward), ((v,w),backward)):
                enlarged = list(rows)
                enlarged[arc[0]] |= 1 << arc[1]
                require(len(set(order)) == n and is_path(enlarged,order) and not is_path(rows,order),
                        'completion necessarily introduces a spanning order')
    print('Seed ports, one-deletion decoder, unavoidable completion paths and determinant verified.')


def verify_odd_family():
    old = [p for p in permutations(range(6)) if is_path(SEED, p)]
    relaxed = list(SEED)
    relaxed[4] |= 1 << 2
    through = sum((4,2) in zip(p, p[1:]) and is_path(relaxed, p)
                  for p in permutations(range(6)))
    require((through, sum(p[0] == 2 for p in old), sum(p[-1] == 4 for p in old),
             sum((p[0],p[-1]) == (2,4) for p in old)) == (12,6,7,2), 'odd rooted counts')
    for d in (*range(66), 68, 355, 369, 511, 512):
        row = attach_chain(d, 4, 2)
        h, w = 25 + 2*d, len(row)-1
        require(height(row) == h and det_at(row,1) == 3-h, 'odd family determinant and count')
        reduced = induced(row, [i for i in range(len(row)) if i != 6])
        require(reduced == (attach_chain(d//2, 4, 2) if d else SEED), 'odd-only descent')
        for j in (1,3):
            suffix = next(p for p in permutations(set(range(6))-{j})
                          if p[0] == 2 and p[-1] == 4 and is_path(SEED,p))
            plus = tuple(range(6,w+1)) + next(p for p in old if p[0] == j)
            minus = (j,w) + suffix + tuple(range(6,w))
            for (u,v), order in (((j,w), minus), ((w,j), plus)):
                filled = list(row)
                filled[u] |= 1 << v
                require(is_path(filled,order) and not is_path(row,order), 'odd completion gap')
    print('Odd-only returns: both endpoints, determinant, digit deletion and two forced new orders.')


def verify_multiplier():
    n = 5
    base = [sum(1 << j for j in range(i+1,n)) for i in range(n)]
    base[0] ^= 1 << 4
    base[4] |= 1
    base[2] ^= 1 << 4
    cells = []
    for choice in (None,(2,4),(4,2)):
        rows = base.copy()
        if choice:
            rows[choice[0]] |= 1 << choice[1]
        cells.append({p for p in permutations(range(n)) if is_path(rows,p)})
    common, left, right = cells
    require((len(common),len(left-common),len(right-common)) == (7,2,2)
            and left & right == common, 'one-hole sevenfold block')

    a = [78,60,56,48,33,65,30]
    def block_sum(t,u):
        n = len(t)
        forward = ((1 << len(u))-1) << n
        return tuple(r|forward for r in t) + tuple(r << n for r in u)

    old = {p for p in permutations(range(7)) if is_path(a, p)}
    require(height(block_sum(a,base)) == 735, 'one-hole lift left')
    a[2] ^= 1 << 6
    a[6] ^= 1 << 2
    new = {p for p in permutations(range(7)) if is_path(a,p)}
    require(height(block_sum(a,base)) == 763, 'one-hole lift right')
    require((len(old & new), len(old-new), len(new-old)) == (79,26,30), 'base flip cells')
    print('One-hole multiplier: 7 common orders, 2 gained on either filling; literal 735 and 763.')


def verify_companion():
    rows = (2, 4, 3)
    for z in range(-2, 4):
        require(det_at(rows, z) == 1-z*z-z**3, 'level-23 companion determinant')
    require(height(rows) == 3, 'three-vertex integer adjacency count')
    def action(x):
        return sum(((x & row).bit_count() % 2) << i for i, row in enumerate(rows))
    v, orbit = 1, []
    while v not in orbit:
        orbit.append(v)
        v = action(v)
    require(v == 1 and sorted(orbit) == list(range(1, 8)), 'seven nonzero binary vectors')
    cycle = tuple(1 << ((i+1) % 7) for i in range(7))
    require(height(cycle) == 7, 'seven cuts of the orbit')
    counts = []
    for choice in range(8):
        steps = [7-i if choice & (1 << (i-1)) else i for i in (1,2,3)]
        t = tuple(sum(1 << ((i+j) % 7) for j in steps) for i in range(7))
        counts.append(height(t))
    require(sorted(counts) == [175]*6 + [189]*2, 'all equivariant orientations')
    print('The cubic of discriminant -23 gives a seven-cycle over F2; homogeneous orientations verified.')


if __name__ == '__main__':
    verify_family()
    verify_odd_family()
    verify_multiplier()
    verify_companion()
