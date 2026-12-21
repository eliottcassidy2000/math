"""Tournament scores, the Gaussian chart, and projected one-edge distances."""
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations, product

P = tuple(combinations(range(5), 2))
PERMS = tuple(permutations(range(5)))
T = (0, 1, 57, -57, -1)
DIG = {sum(T[x]*5**i for i, x in enumerate(w)) % 125: w
       for w in product(range(5), repeat=3)}
ZERO = (0, 0, 0)


def check(ok, *detail):
    if not ok:
        raise AssertionError(detail)


def add(u, v, k=1):
    return tuple((a+k*b) % 5 for a, b in zip(u, v))


def profile(v):
    w = v + (-sum(v) % 5, 0)
    return min(''.join(map(str, sorted((x+j) % 5 for x in w))) for j in range(5))


def tournament(t):
    a = [[0]*5 for _ in range(5)]
    for k, (i, j) in enumerate(P):
        a[i][j] = (t >> k) & 1
        a[j][i] = 1-a[i][j]
    d = list(map(sum, a))
    v = tuple((x-d[4]) % 5 for x in d[:3])
    rep = min(sum(a[p[i]][p[j]] << k for k, (i, j) in enumerate(P)) for p in PERMS)
    return v, rep


def graph():
    cases = list(map(tournament, range(1024)))
    fibers = defaultdict(Counter)
    vertices = defaultdict(set)
    for t, (v, rep) in enumerate(cases):
        fibers[profile(v)][rep] += 1
        for k in range(10):
            vertices[v].add(cases[t ^ (1 << k)][0])
    roots = vertices[ZERO]
    check(len(vertices) == 125 and len(roots) == 20)
    check(all(profile(v) == '00014' for v in roots))
    for v in vertices:
        check(vertices[v] == {add(v, r) for r in roots})
    dist, queue = {ZERO: 0}, deque([ZERO])
    while queue:
        u = queue.popleft()
        for v in vertices[u]:
            if v not in dist:
                dist[v] = dist[u]+1
                queue.append(v)
    check(Counter(dist.values()) == {0: 1, 1: 20, 2: 80, 3: 24})
    for p, expected in zip(sorted(fibers), [(1, 1, 1, 24), (20, 3, 3, 280),
                                           (20, 3, 1, 120), (30, 2, 0, 240),
                                           (30, 2, 2, 240), (24, 1, 1, 120)]):
        labels = [v for v in vertices if profile(v) == p]
        count = fibers[p]
        data = (len(labels), len(count), sum(cases[1023-r][1] == r for r in count),
                sum(count.values()))
        check(data == expected, p, data)
        doubled = {profile(add(v, v)) for v in labels}
        check(len(doubled) == 1)
        print(p, *data, 'doubled', next(iter(doubled)))
    return dist


def lift(a, b, c, B, C, h):
    z = c + a*h[b*pow(a, 3, 5) % 5]
    return add(add((0, 0, a), B, b), C, z)


def witness(dist, B, C, h, size):
    F = [lift(*DIG[j], B, C, h) for j in range(125)]
    check(set(F) == set(dist))
    check(all(F[57*j % 125] == add(F[j], F[j]) for j in range(125)))
    costs = {}
    for step in (1, 57):
        for j in range(125):
            delta = add(F[(j+step) % 125], F[j], -1)
            check(profile(delta) in ('00014', '00023'))
            costs[step, j] = dist[delta]
    check(Counter(costs.values()) == {1: 125, 2: 125})
    words = Counter((costs[1,j], costs[57,(j+1) % 125],
                     costs[1,(j+57) % 125], costs[57,j]) for j in range(125))
    check(len(words) == size)
    n = sum(costs[1,j] == 1 for j in range(125))
    if size == 12:
        check(n == 85)
        check(sum(w[:2] == w[2:] for w in words) == 4)
    print('square words', size, 'horizontal unit costs', n, 'total cost', sum(costs.values()))


def main():
    dist = graph()
    check(len(DIG) == 125 and 57**2 % 125 == 124)
    witness(dist, (0,1,2), (4,1,1), (0,0,4,4,0), 12)
    witness(dist, (0,2,4), (2,0,1), (0,4,3,3,0), 16)


if __name__ == '__main__':
    main()
