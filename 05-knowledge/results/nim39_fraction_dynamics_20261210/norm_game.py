"""Conway-basis norm-circle games and direct restricted Tartan mex certificates."""
from functools import cache


@cache
def nim_product(x, y, bits):
    if bits == 1:
        return x & y
    half = bits // 2
    q = 1 << half
    a, b = x % q, x // q
    c, d = y % q, y // q
    bd = nim_product(b, d, half)
    low = nim_product(a, c, half) ^ nim_product(bd, q // 2, half)
    high = nim_product(a, d, half) ^ nim_product(b, c, half) ^ bd
    return low | high << half


def circle(m):
    q = 1 << m
    for generator in range(1, q):
        logarithm, exponential = {}, []
        x = 1
        while x not in logarithm:
            logarithm[x] = len(exponential)
            exponential.append(x)
            x = nim_product(x, generator, m)
        if len(logarithm) == q - 1:
            break

    def product(x, y):
        if x == 0 or y == 0:
            return 0
        return exponential[(logarithm[x] + logarithm[y]) % (q - 1)]

    # Parametrize 1 + 1/(z+alpha) for z in the lower field, together with 1.
    result = {1}
    for z in range(q):
        den = product(z, z) ^ z ^ (q // 2)
        b = exponential[-logarithm[den] % (q - 1)]
        a = 1 ^ product(z ^ 1, b)
        result.add(a | b << m)
    assert len(result) == q + 1
    return result


def linear_value(basis, word):
    value = 0
    while word:
        bit = word & -word
        value ^= basis[bit.bit_length() - 1]
        word ^= bit
    return value


def grundy_columns(bits, masks):
    by_pivot = [[] for _ in range(bits)]
    for mask in masks:
        by_pivot[mask.bit_length() - 1].append(mask)
    basis = []
    for i, group in enumerate(by_pivot):
        options = {linear_value(basis, d ^ (1 << i)) for d in group}
        g = 0
        while g in options:
            g += 1
        basis.append(g)
    return basis


def projected(m, x):
    if m == 1:
        return x
    return (x & 1) | ((x >> (3*m // 2)) << 1)


def board_check(m, units):
    n = 2*m
    by_cell = []
    for a in range(1, 1 << n):
        for b in range(1, 1 << n):
            if nim_product(a, b, n) in units:
                rectangle = sum(b << (i*n) for i in range(n) if (a >> i) & 1)
                by_cell.append(rectangle)
    basis = grundy_columns(n*n, by_cell)
    expected = [projected(m, nim_product(1 << i, 1 << j, n))
                for i in range(n) for j in range(n)]
    assert basis == expected
    print(f'{n} by {n} board: {len(by_cell)} allowed masks, all {n*n} columns match')


if __name__ == '__main__':
    for m in (1, 2, 4, 8, 16):
        units = circle(m)
        assert grundy_columns(2*m, units) == [projected(m, 1 << i) for i in range(2*m)]
        if m >= 2:
            k = 1 << (m//2)
            assert {u for u in units if u >> (3*m//2) == 0} == {1}
            images = {projected(m,u) for u in units}
            assert images == set(range(1, 2*k))
            print(f'circle {len(units)}: {2*k} Grundy values')
        if m <= 4:
            board_check(m, units)


def check_chess_readings():
    n = 8
    columns = [nim_product(1 << i, 1 << j, n) for i in range(n) for j in range(n)]
    scans = []
    for key in (lambda i,j:i, lambda i,j:j, lambda i,j:i+j, lambda i,j:i-j):
        lines = {}
        for i in range(n):
            for j in range(n):
                line = key(i,j)
                lines[line] = lines.get(line,0) | (1 << (n*i+j))
        scans.extend(lines.values())

    def rank(words):
        pivots = {}
        for word in words:
            while word and word.bit_length() in pivots:
                word ^= pivots[word.bit_length()]
            if word:
                pivots[word.bit_length()] = word
        return len(pivots)

    full = [sum(((x >> i) & 1) << a for a,x in enumerate(columns)) for i in range(n)]
    assert rank(scans) == 39 and rank(scans+full) == 46
    assert rank(scans+[linear_value(full,26)]) == 39
    assert rank(scans+[full[i] for i in (0,6,7)]) == 42

    positive = [(3,2), (2,0), (1,3), (0,1)]
    negative = [(2,3), (3,1), (0,2), (1,0)]
    switches, used = [], 0
    for i,j in [(0,1),(0,3),(4,2)]:
        masks = [sum(1 << ((i+r)*n+j+c) for r,c in cells)
                 for cells in (positive,negative)]
        assert all((s & masks[0]).bit_count() == (s & masks[1]).bit_count() for s in scans)
        mask = masks[0] ^ masks[1]
        assert not (mask & used)
        used |= mask
        switches.append(projected(4, linear_value(columns,mask)))
    assert switches == [3,5,4] and rank(switches) == 3
    print('39 line parities, one visible full-value bit, eight outcomes in one integer fiber')


if __name__ == '__main__':
    check_chess_readings()


def check_rotations():
    from collections import Counter
    from functools import reduce
    from itertools import combinations
    from operator import xor

    def rank(columns):
        pivots = {}
        for x in columns:
            while x and x.bit_length() in pivots:
                x ^= pivots[x.bit_length()]
            if x:
                pivots[x.bit_length()] = x
        return len(pivots)

    for m, seed in [(2,(1,8)), (4,(1,72,76))]:
        units = sorted(circle(m))
        rows = {}
        for a in units:
            cols = [projected(m, nim_product(a, 1 << j, 2*m)) for j in range(2*m)]
            rows[a] = [sum(((x >> i) & 1) << j for j,x in enumerate(cols))
                       for i in range(1+m//2)]
        assert rank([v for a in seed for v in rows[a]]) == 2*m
        if m == 4:
            for size, good, joint in [(3,476,586), (4,2346,2366), (5,6188,6188)]:
                counts = Counter()
                for subset in combinations(units,size):
                    probes = [v for a in subset for v in rows[a]]
                    complete = rank(probes) == 2*m
                    counts['good'] += complete
                    counts['joint'] += rank(probes+[26]) == 2*m
                    if size == 4 and not complete:
                        assert reduce(xor,subset) not in rows
                assert (counts['good'],counts['joint']) == (good,joint)
                print(f'{size} unit rotations: {good} complete, {joint} with chess parity')


if __name__ == '__main__':
    check_rotations()
