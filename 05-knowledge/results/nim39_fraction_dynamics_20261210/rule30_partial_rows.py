"""Minimum-rank witnesses from the first eastern trace. Python 3.10+."""
from itertools import combinations


def traces(n):
    a = 1
    e, c = bytearray(), bytearray()
    for t in range(n+1):
        e.append((a >> (t+1)) & 1)
        c.append((a >> t) & 1)
        a = (a << 2) ^ (a | (a << 1))

    def pack(z):
        return int("".join(map(str, z[::-1])), 2)

    return pack(e), pack(c)


def report(m, c, offsets, n):
    y = (m << 1) & ~m
    k = m | (m << 1)
    if (c ^ y) & k & ((1 << n)-1):
        raise ArithmeticError("orientation or read error")
    cols = [(k >> v, y >> v) for v in offsets]
    starts = (1 << (n-max(offsets)))-1
    survivors = {0}
    best = (n, 0)

    def count(i, known, values, mask):
        nonlocal best
        if not i:
            if mask:
                witnesses = (known & values).bit_count()
                best = min(best, (witnesses, mask))
                if not witnesses:
                    survivors.add(mask)
            return
        a, b = cols[i-1]
        count(i-1, known, values, mask)
        count(i-1, known & a, values ^ b, mask | (1 << (i-1)))

    count(len(cols), starts, 0, 0)
    # A two-dimensional surviving subspace needs a full XOR triple.
    dim = len(survivors).bit_length()-1
    if 1 < dim and len(survivors) <= 2000:
        if not any(a ^ b in survivors for a, b in combinations(survivors-{0}, 2)):
            dim = 1
    print(len(cols), max(offsets), len(survivors), best, len(cols)-dim, flush=True)


if __name__ == "__main__":
    n = 1 << 17
    e, c = traces(n)
    m = e & (e >> 1)
    fibs = [1, 2]
    for _ in range(15):
        fibs.append(fibs[-1]+fibs[-2])
    for offsets in ([1 << j for j in range(17)], fibs, range(18), range(0, 34, 2)):
        for d in (12, 13, 14, 15, len(offsets)):
            report(m, c, offsets[:d], n)
