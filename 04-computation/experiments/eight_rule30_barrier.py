"""A controlled Rule 30 example preserving seven individual repeat bounds."""
from eight_rule30_mask import scalar


def check(test):
    if not test:
        raise ArithmeticError("failed barrier check")


DRIVE = [0]*9 + [1]*47 + [0, 0, 1, 1, 1, 1, 0, 1]


def outputs(x, y):
    raw = [(x >> i) & (x >> (i+1)) & 1 for i in range(6)]
    return raw + [raw[0] ^ ((y >> 1) & (y >> 2) & 1)]


def block(z):
    x, out = 0, []
    for i, c in enumerate(DRIVE):
        y = scalar(x, 8, c, z*int(i == 0))
        out.append(outputs(x, y))
        x = y
    check(x == 0)
    return out


def initial():
    x, out = 1, []
    for t in range(504):
        y = (x << 2) ^ (x | (x << 1))
        out.append(outputs(x >> (t+1), y >> (t+2)))
        x = y
    check((x >> 504) & 511 == 1)
    return out + [[0]*7 for _ in range(8)]


def max_excess(x):
    # At a wildcard we permit both values separately in every comparison.
    n = len(x)
    worst = -n
    for s in range(1, n//10+1):
        end = n
        for t in reversed(range(n-s)):
            if x[t] != x[t+s] and 2 not in (x[t], x[t+s]):
                end = t+s
            worst = max(worst, end-2*t-10*s)
    return worst


def west_witness(z):
    # Reconstruct the western time-zero row using the center and site 1.
    x, c, e = 1, [], []
    for t in range(504):
        c.append((x >> t) & 1)
        e.append((x >> (t+1)) & 1)
        x = (x << 2) ^ (x | (x << 1))
    c += [0]*8 + DRIVE
    e += [0]*8
    x = 0
    for t, a in enumerate(DRIVE):
        e.append(x & 1)
        x = scalar(x, 8, a, z*int(t == 0))
    west = []
    while len(c) > 1:
        e, c = c, [u ^ (a | b) for u, a, b in zip(c[1:], c, e)]
        west.append(c[0])
    return west


def main():
    check(len(DRIVE) == 64)
    check(all(DRIVE != DRIVE[i:]+DRIVE[:i] for i in range(1, 64)))
    w, v = west_witness(0), west_witness(1)
    check(w.index(1) == v.index(1) == 503)
    check(next(j for j, pair in enumerate(zip(w, v), 1) if pair[0] != pair[1]) == 521)
    A, B = block(0), block(1)
    bounds = []
    for j, phase in enumerate([8, 7, 6, 5, 4, 3, 6]):
        check((A[phase][j], B[phase][j]) == (0, 1))
        check(A[63][j] == B[63][j] == 1)
        possible = {i for i in range(64) if A[i][j] or B[i][j]}
        bounds.append(max(next(k for k in range(1, 33)
                               if (63+k*s) % 64 not in possible)
                          for s in range(1, 64)))
    check(bounds == [2, 3, 2, 3, 2, 2, 3])
    unknown = [[p if p == q else 2 for p, q in zip(u, v)] for u, v in zip(A, B)]
    out = initial()
    for i in range(8):
        out += B if i.bit_count() % 2 else A
        out += unknown
    check(len(out) == 1536)
    excess = [max_excess(x) for x in zip(*out)]
    check(excess == [-7, -7, -5, -5, -3, -3, -8])
    print("maximum marker steps", bounds, "maximum finite excess", excess)


if __name__ == "__main__":
    main()
