"""Accepted ancestry at the marker, finite prefix bounds and shifted prime controls."""
from itertools import product, accumulate
from math import isqrt


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def marker(first, drivers):
    m = [first]
    for d in drivers:
        m.append(abs(m[-1]-d))
    if m[-1] != 1:
        return
    check(all(x % 3 for x in m))
    paid = {i for i, d in enumerate(drivers) if d & m[i] & 1}
    # Follow the actual larger parent of the final one back to its first exit.
    live = set()
    for i in reversed(range(len(drivers))):
        if i in paid:
            live.add(i)
        if m[i] < drivers[i]:
            break
    r = max((i for i, d in enumerate(drivers) if m[i] < d), default=-1)
    start = r+1
    tail = drivers[start:]
    J = sum(d % 2 for d in tail)
    C = sum(d//6 for d in tail)
    z = int(r in paid)
    K = len(live)
    check(live == {i for i in paid if i >= r})
    check(m[start] == 1+3*J+6*C and K == z + J//2)
    if r == -1:
        check(first >= 6*K+1)
    else:
        check(m[r] % 3 == 2 and drivers[r] >= 6*K+3)
        if z:
            check(J % 2 and m[r] >= 5)
    return m, paid, r, live


def prefix_parents(y):
    partial = {(0,), (1,)}
    for cell in y[:-1]:
        partial = {x+(v,) for x in partial
                   for v in (x[-1]+cell, x[-1]-cell) if v >= 0}
    return partial


def cap(p):
    best = {(1,)*p: 0}
    pending = set(best)
    stopped = -1
    while pending:
        y = pending.pop()
        for x in prefix_parents(y):
            check(tuple(abs(a-b) for a, b in zip(x, x[1:])) == y[:-1])
            check(x[-1] <= 1 << (p-1))
            value = best[y] + (x[-1] % 2 == 1 and y[-1] % 2 == 0)
            if x[-1] % 3 == 2:
                stopped = max(stopped, value)
            if x[-1] % 3 == 1 and x[-1] >= y[-1] and value > best.get(x, -1):
                best[x] = value
                pending.add(x)
    return len(best), max(best.values()), stopped


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def route(a, t, j):
    xs = [j]
    while t:
        t -= 1
        b, c = a[t][j:j+2]
        check(b != c)
        j += b < c
        xs.append(j)
    return xs[::-1]


def control(q, g, s, starts):
    labels = list(accumulate((2*h for h in g), initial=q))
    check([v for v in range(q, labels[-1]+1) if prime(v)] == labels)
    a = [g]
    while len(a[-1]) > 1:
        v = a[-1]
        a.append([abs(b-c) for b, c in zip(v, v[1:])])
    N = len(g)-1
    p = N-s
    w = [v[0] for v in a]
    check(max(w[:-1]) == 1 and w[-1] == 2 and a[s] == [1]*p+[3])
    x = route(a, N, 0)
    y = route(a, s, p-1)
    check([v[j] for v, j in zip(a, x)] == [6, 4]+[3]*(s-1)+[2]*p)
    check(x[:s] == y[:s])
    m, paid, r, live = marker(a[2][p-1], [v[p] for v in a[2:s]])
    check(m == [v[p-1] for v in a[2:s+1]])
    check({i+2 for i in paid} == starts and r+2 == s-1 and not live)
    if N == 12:
        check(a[2][4:7] == [3, 3, 0] and x[2:4] == [5, 5])
        check(a[3][4:6] == [0, 3] and a[4][4:6] == [3, 3])
    print("shift", q, labels[-1], "wall", w, "marker", m, "path", x)


def main():
    runs = terminals = surviving = 0
    for length in range(7):
        for ds in product(range(0, 13, 3), repeat=length):
            for start in range(1, 14):
                runs += 1
                result = marker(start, ds)
                if result:
                    terminals += 1
                    surviving += bool(result[-1])
    print("strips, end one, positive survival", runs, terminals, surviving)
    for start, ds, alive in [(7, [3, 3], {0}), (5, [9, 3], {0}), (1, [3, 3], set())]:
        check(marker(start, ds)[-1] == alive)
    for p, expected in enumerate([(1, 0, -1), (2, 0, 0), (6, 0, 0), (10, 1, 1),
                                  (140, 2, 2), (972, 4, 4), (17987, 6, 7)], 1):
        answer = cap(p)
        check(answer == expected)
        print("prefix", p, *answer)
    control(3462287, [1, 2, 4, 3, 2, 6, 7, 3], 5, {3})
    control(1695352277, [1, 2, 3, 1, 3, 2, 6, 7, 8, 9, 10, 14, 10], 8, {2, 6})


if __name__ == '__main__':
    main()
