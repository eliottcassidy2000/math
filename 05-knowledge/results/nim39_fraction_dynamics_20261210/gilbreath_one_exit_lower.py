"""Trace the common-core one-payment construction by integer comparisons."""


def build(level, seed=0):
    distances = [seed]
    drive = [2]*(seed+1)
    # Payments are numbered starting at the first difference of the actual word.
    paid = {seed: 1}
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


def check(level, seed=0, e=2):
    top, drive, distances, paid = build(level, seed)
    top = [e+1 if a == 3 else a for a in top]
    drive = [e if a == 2 else a for a in drive]
    T = len(drive)
    if seed:
        p = seed+level+1
        assert T == p << level
        assert drive[0] == e
        assert [i for i, x in enumerate(top[T:2*T-p+1]) if x] == [
            T-(T >> l)+l for l in range(level)]
        assert [paid[x] for x in distances[:-1]] == [
            T-(p << i)+1 for i in range(level)]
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
    assert set(a[:T-seed]) <= {1, e}
    assert [x for x, v in enumerate(a[::-1]) if v == e and x >= seed] == distances
    origins = []
    for x in distances:
        i = T-1-x
        assert count[i] == 1 and last[i] == (paid[x], T-1, 1, e+1)
        assert source[i] >= T and top[source[i]] == e+1
        origins.append(source[i]-T)
    if seed:
        assert origins == [T//2+1]*(level-1)+[0, 0]
        if e == 4:
            D = T//4
            assert distances[-3] < seed+D < distances[-2]
            v = a[::-1][seed:seed+D+1]
            z = source[::-1][seed:seed+D+1]
            assert v[0] == 4 and v[-1] == 1 and set(v) == {1, 4}
            while len(v) > 1:
                z = [z[i+(u < w)] for i, (u, w) in enumerate(zip(v, v[1:]))]
                v = [abs(u-w) for u, w in zip(v, v[1:])]
                assert len(v) == 1 or 0 in v
            assert v == [3] and z == [T+T//2+1]
    return T, len(distances), len(set(origins)), origins


if __name__ == "__main__":
    print("depth, runs, distinct sources, origins in order of increasing distance")
    for level in range(9):
        print(*check(level))
    print("one-site family, including the outer pair")
    for j in range(2, 8):
        p = 1 << (2*j).bit_length()
        answer = check(j, p-j-1, 4)
        print(*answer)
        if j <= 6:
            for e in (2, 3, 6, 33):
                assert check(j, p-j-1, e) == answer
