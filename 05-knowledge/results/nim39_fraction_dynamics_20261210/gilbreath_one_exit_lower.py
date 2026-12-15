"""Trace the common-core one-payment construction by integer comparisons."""


def build(level):
    distances = [0]
    drive = [2]
    # Payments are numbered starting at the first difference of the actual word.
    paid = {0: 1}
    for _ in range(level):
        m = distances[-1]
        P = 1 << m.bit_length()
        n = m+P+1
        drive = ([2]+[2-int(not (i & ~m)) for i in range(m+1)]
                 +[2]*(P-m)+drive[1:])
        assert len(drive) == n+1
        paid = {x: t+P+1 for x, t in paid.items() if x < m}
        paid[m] = m+3
        paid[n] = 1
        distances.append(n)

    # The left edge of this binary triangle prescribes the boundary toggles.
    edge = [1]+[int(u != v) for u, v in zip(drive, drive[1:])]
    core = []
    while edge:
        core.append(3*edge[0])
        edge = [a ^ b for a, b in zip(edge, edge[1:])]
    T = len(core)
    return [1]*T+core, drive, distances, paid


def check(level):
    top, drive, distances, paid = build(level)
    T = len(drive)
    a = top
    source = list(range(len(a)))
    count = [0]*len(a)
    last = [None]*len(a)
    for step in range(1, T+1):
        new = []
        parents = []
        payments = []
        recent = []
        for i, (u, v) in enumerate(zip(a, a[1:])):
            win = i+(v > u)
            new.append(abs(v-u))
            parents.append(source[win])
            payments.append(count[win]+int(min(u, v) > 0))
            recent.append((step, i, u, v) if min(u, v) else last[win])
        a, source, count, last = new, parents, payments, recent
        assert a[T-1] == drive[step-1]
    assert set(a) <= {1, 2}
    assert [x for x, v in enumerate(a[::-1]) if v == 2] == distances
    origins = []
    for x in distances:
        i = T-1-x
        assert count[i] == 1 and last[i] == (paid[x], T-1, 1, 3)
        assert source[i] >= T and top[source[i]] == 3
        origins.append(source[i]-T)
    return T, len(distances), len(set(origins)), origins


if __name__ == "__main__":
    print("depth, runs, distinct sources, origins in order of increasing distance")
    for level in range(9):
        print(*check(level))
