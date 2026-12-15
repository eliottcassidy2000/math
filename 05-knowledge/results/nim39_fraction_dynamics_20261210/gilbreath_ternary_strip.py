"""Deterministic finite probes for GILBREATH-TERNARY-STRIP.md."""
from collections import Counter, defaultdict
from itertools import product


def difference(row):
    return tuple(abs(x - y) for x, y in zip(row, row[1:]))


def viable(row):
    return row[-1] != 0 and next(x for x in row if x) == 1


def addresses(width, driver):
    """B_t in coordinate order, including the origin and the final hit."""
    step = [0] * (width - 1) + [1]
    pos = [0] * width
    yield tuple(pos)
    for bit in driver:
        for i in range(width - 2, -1, -1):
            step[i] ^= step[i + 1]  # solve J step_new = step_old
        if bit:
            pos = [x ^ y for x, y in zip(pos, step)]
        yield tuple(pos)


def memory_rank(parity, t, q):
    runs = ''.join(map(str, parity)).split('1')
    rank = sum(max(0, len(run) - t) for run in runs[1:-1])
    last = len(runs[-1])
    if last:
        rank += min(last - 1, max(0, last + q - t))
    return rank


def check_drivers(u):
    fibers = defaultdict(list)
    for a in product(range(3), repeat=u):
        if viable(a):
            fibers[tuple(x % 2 for x in a)].append(a)
    assert len(fibers) == 2**u - 1
    assert sum(map(len, fibers.values())) == 3**(u - 1)

    def visit(driver, states, killed):
        t = len(driver)
        q = next((i for i, b in enumerate(driver) if b), t)
        for parity, lifts in states.items():
            counts = Counter(lifts)
            assert len(counts) == 2**memory_rank(parity, t, q)
            assert len(set(counts.values())) == 1
            if parity not in killed:
                assert all(map(viable, lifts)) or not any(map(viable, lifts))
                if not viable(lifts[0]):
                    killed.add(parity)
        assert killed == set(addresses(u, driver)) - {(0,) * u}
        if t == u + 1:
            return len(states)
        tests = len(states)
        for bit in (0, 1):
            children = {p: [difference(a + (3 * bit,)) for a in lifts]
                        for p, lifts in states.items()}
            tests += visit(driver + (bit,), children, killed.copy())
        return tests

    return visit((), fibers, set())


def triangle(g):
    rows = [g]
    while len(rows[-1]) > 1:
        rows.append(difference(rows[-1]))
    return rows


def winner(rows):
    """Backward steps as (direction, payment), then reverse to forward dates."""
    site = 0
    path = []
    for row in reversed(rows[:-1]):
        left, right = row[site:site + 2]
        assert left != right
        path.append((right > left, min(left, right)))
        site += right > left
    return path[::-1]


def check_replacements():
    tapes = cuts = lifts = 0
    for n in range(1, 8):
        for tail in product(range(6), repeat=n):
            tapes += 1
            rows = triangle((1,) + tail)
            wall = [a[0] for a in rows]
            if not wall[n] or wall[n] % 2 or max(wall[:-1]) > 1:
                continue
            s = max(i for i in range(n) if wall[i])
            u = n - s
            path = winner(rows)
            for j in range(s, -1, -1):
                if j < s and path[j][1]:
                    break
                cuts += 1
                p = tuple(x % 2 for x in rows[j][:u])
                driver = [a[u] % 2 for a in rows[j:s + 1]]
                hits = list(addresses(u, driver))
                assert hits[-1] == p and p not in hits[:-1]
                suffix = tuple(3 * (x % 2) for x in rows[j][u:])
                for prefix in product(*[(1,) if b else (0, 2) for b in p]):
                    if not viable(prefix):
                        continue
                    lifts += 1
                    model = triangle(prefix + suffix)
                    assert [a[0] for a in model] == wall[j:n] + [2]
                    assert winner(model) == path[j:]
    return tapes, cuts, lifts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print("Parity-state and driver pairs:", sum(check_drivers(u) for u in range(1, 8)))
    print("Tapes, constant cuts, viable replacements:", check_replacements())
