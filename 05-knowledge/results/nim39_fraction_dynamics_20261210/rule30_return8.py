"""Exact moving-strip certificates for RULE30-RETURN8.md, Python 3.10+."""

from itertools import product

EAST = 34
WEST = 48
PERIOD = 1 << 18


def east_profiles():
    # A period-p word has bit i at time i. At doubling, the two lifts are
    # interchanged by advancing p ticks, fixing everything upstream.
    checked = [0] * EAST
    max_period = [0] * EAST
    best = (EAST + 1) * PERIOD
    witness = None

    def visit(k, p, a, b, total, start):
        nonlocal best, witness
        if total >= best:
            return
        v = a | b
        step = 1
        while step < p:
            v ^= v << step
            step *= 2
        mask = (1 << p) - 1
        d = (v << 1) & mask
        if (v >> (p - 1)) & 1:
            options = [d | ((mask ^ d) << p)]
            a |= a << p
            b |= b << p
            p *= 2
            mask = (1 << p) - 1
        else:
            options = (d, mask ^ d)
        assert PERIOD % p == 0
        for c in options:
            two_later = (c >> 2) | ((c << (p - 2)) & mask)
            cost = total + (a ^ two_later).bit_count() * (PERIOD // p)
            checked[k] += 1
            max_period[k] = max(max_period[k], p)
            code = start | ((c & 1) << k)
            if k + 1 < EAST:
                visit(k + 1, p, b, c, cost, code)
            elif cost < best:
                best, witness = cost, code

    visit(1, 2, 2, 2, PERIOD, 0)
    assert best == 8389 * (PERIOD // 512)
    print("East nodes visited", sum(checked), "terminal", checked[-1])
    print("Minimum in 2^18 ticks", best, "attained from", witness)
    print("Largest period visited", max(max_period))

    # Direct scalar time stepping of the minimizing row, with alternating padding.
    mask = (1 << (EAST + 2)) - 1

    def tick(r):
        return ((r ^ ((r << 1) | (r << 2))) & mask & ~3) | (3 ^ (r & 3))

    x = (witness << 2) | 1
    y = tick(x)
    score = 0
    for _ in range(PERIOD):
        z = tick(y)
        score += ((x ^ (z >> 2)) & (mask >> 2)).bit_count()
        x, y = y, z
    assert x == (witness << 2) | 1 and score == best


def west_profiles():
    profiles = {((1,),)}
    settled = 1
    for k in range(1, WEST):
        new = set()
        for prev in profiles:
            p = len(prev[-1])
            a = prev[-2] if k >= 2 else (0,) * p
            b = prev[-1]
            for z in (0, 1):
                c = []
                for i in range(2 * p):
                    c.append(z)
                    z = a[i % p] ^ (b[i % p] | z)
                if z != c[0]:
                    continue
                if c[p] == c[0]:
                    new.add(prev + (tuple(c[:p]),))
                else:
                    new.add(tuple(v * 2 for v in prev) + (tuple(c),))
        settled += max(len(u[-1]) for u in profiles)
        profiles = new

    scores = []
    for u in profiles:
        p = len(u[-1])
        for j in range(p):
            scores.append(sum((u[i-2][j] if i >= 2 else 0) ^ u[i][(j+2) % p]
                              for i in range(WEST)))
    print("West settling horizon", settled, "phases", len(profiles),
          "minimum per tick", min(scores))
    assert (settled, len(profiles), min(scores)) == (242, 8, 21)


def quiet_cycles():
    cycles = set()
    for start in product(range(4), repeat=2):
        a, b = start
        seen = set()
        while (a, b) not in seen:
            seen.add((a, b))
            a, b = ((a >> 1) | ((a & 1) << 1)) ^ (a | b), a
        if start == (a, b):
            cycles.add(start)
    assert cycles == {(0, 0), (0, 3), (3, 0)}
    print("Cyclic quiet pairs", sorted(cycles))


if __name__ == "__main__":
    quiet_cycles()
    west_profiles()
    east_profiles()
