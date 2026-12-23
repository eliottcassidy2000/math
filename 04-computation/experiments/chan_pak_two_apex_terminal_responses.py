"""Check universal terminal tests by exact transfer and independent enumeration."""
from collections import Counter
from itertools import product, permutations


def check(v):
    if not v:
        raise ArithmeticError('terminal test failed')


STATES = list(product(range(2), range(2), range(3), range(2)))
ENDS = ('1302', '1120', '1300', '1122')


def step(state, d):
    r, m, n, p = state
    x, y = divmod(int(d), 2)
    if r:
        x, y = y, x
    yield r, 1-x, n, p
    if n != 2 or x:
        yield r, m, 1-y, p
    if p or y:
        yield r, m, n, 1


def row(w):
    counts = Counter({(r, 1, 2, 0): 1 for r in range(2)})
    for d in w:
        nxt = Counter()
        for state, c in counts.items():
            for target in step(state, d):
                nxt[target] += c
        counts = nxt
    return [counts[s] for s in STATES]


def column(w):
    v = {s: int(m and (n == 1 or (n == 2 and r == 0)))
         for s in STATES for r, m, n, p in [s]}
    for d in w[::-1]:
        v = {s: sum(v[t] for t in step(s, d)) for s in STATES}
    return [v[s] for s in STATES]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rank(rows):
    pivots = {}
    for a in rows:
        for j in range(len(a)):
            if not a[j] % 101:
                continue
            if j not in pivots:
                pivots[j] = [x*pow(a[j], -1, 101) % 101 for x in a]
                break
            a = [(x-a[j]*y) % 101 for x, y in zip(a, pivots[j])]
    return len(pivots)


def brute(w):
    n = len(w)

    def arc(i, j):
        if i < n and j < n:
            return i < j
        if i >= n and j >= n:
            return i < j
        if i < n:
            return not arc(j, i)
        return int(w[j]) & (2 if i == n else 1)

    return sum(all(arc(i, j) for i, j in zip(p, p[1:]))
               for p in permutations(range(n+2)))


def check_kernel(w):
    v = row(w)
    for r in (0, 1):
        t = sum(x for x, s in zip(v, STATES) if s[0] == r and s[2:] == (2, 0))
        u = sum(x for x, s in zip(v, STATES) if s[0] == r and s[2:] == (2, 1))
        v_other = sum(x for x, s in zip(v, STATES) if s[0] != r and
                      s[2] != 2 and s[3] == 0)
        check(t == 1 and u == v_other)
    check(sum(v[:12]) == sum(v[12:]))


def run():
    for prefix, expected in [('', [4, 12, 19, 20]), ('33', [4, 12, 20, 20])]:
        found = []
        for n in range(1, 5):
            X = [prefix+''.join(a) for a in product('0123', repeat=n)]
            for w in X:
                check_kernel(w)
            found.append(rank(row(w) for w in X))
        check(found == expected)
        print('prefix', repr(prefix), 'ranks', found)
    values = list(zip(*map(column, ENDS)))
    delta = [a+b-c-d for a, b, c, d in values]
    for (r, m, n, p), x in zip(STATES, delta):
        check(x == ((5-p if n == 2 else 0) if not r else
                    (-4+(n == 2) if not p else 0)))
    for w in ['', '0', '1', '2', '3', '33', '33021']:
        counts = [dot(row(w), column(z)) for z in ENDS]
        if len(w) <= 1:
            check(counts == [brute(w+z) for z in ENDS])
        a, b, c, d = counts
        check(a+b == c+d+2)
        print(repr(w), counts)
    # A forbidden change to the motif destroys the uniform identity.
    check(dot(row(''), column('1303')) != dot(row(''), column('1302')))
    for n in range(5):
        for letters in product('0123', repeat=n):
            z = ''.join(letters)
            v = dict(zip(STATES, column(z)))
            for r in (0, 1):
                def diff(q):
                    return v[r, 1, q, 1] - v[r, 0, q, 1]
                check(diff(1)-diff(0) == 1)
                check(diff(1) == 1+sum((1 << j) for j, d in enumerate(z)
                                       if not (int(d) & (1 << r))))
    print('all terminal derivative checks passed')


if __name__ == '__main__':
    run()
