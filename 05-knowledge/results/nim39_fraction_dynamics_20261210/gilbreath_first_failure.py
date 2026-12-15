"""Reproduce GILBREATH-FIRST-FAILURE.md. Run python3 -B gilbreath_first_failure.py."""
from itertools import product
import numpy as np

from gilbreath_maximum_cuts import initial_gaps


def smaller(row):
    return [abs(y-x) for x, y in zip(row, row[1:])]


def true_rows(g):
    rows = [list(g)]
    while len(rows[-1]) > 1:
        rows.append(smaller(rows[-1]))
    return rows


def forecast(g):
    """Triangular subset XOR, input length a power of two."""
    w = (g & 1).astype(np.uint8)
    block = 1
    while block < len(w):
        view = w.reshape((-1, 2*block))
        view[:, block:] ^= view[:, :block]
        block *= 2
    return w


def controls():
    tapes = tests = alarms = 0
    for n in range(1, 8):
        for rest in product(range(5), repeat=n):
            tape = (1,)+rest
            a = true_rows(tape)
            tapes += 1
            if max(row[0] for row in a[:-1]) > 1:
                continue
            s = max(i for i in range(n) if a[i][0])
            u = n-s
            h = a[n][0]
            assert h == abs(1-a[s][u])
            for d in range(s+1):
                window = a[d][u:]
                mark = max((i for i, z in enumerate(a[d]) if z % 3), default=0)
                alarm = h % 2 == 0 and u > mark
                if alarm:
                    assert h >= 2
                if max(window) <= 3:
                    assert alarm == (h >= 2)
                    if alarm:
                        assert mark+1 == u and h == 2
                        alarms += 1
                    tests += 1
    print("tapes, cap-three tests, caught failures", tapes, tests, alarms)
    blocks = 0
    for t in (1, 2, 4):
        for v in product(range(6), repeat=t+1):
            height = true_rows(v)[-1][0]
            width = max(v)-min(v)
            if width <= 4:
                assert (height == 4) == (width == 4 and len(set(v)) == 2 and v[0] != v[-1])
                if (v[0]^v[-1]) & 1 and (width <= 2 or width == 3 and len(set(v)) >= 3):
                    assert height == 1
                blocks += 1
    print("diameter tests", blocks)


def prime_certificate():
    n = 1 << 24
    g = initial_gaps(n)
    assert g.max() <= 32767
    g = g.astype(np.int16)
    w = forecast(g)
    black = np.flatnonzero(w)
    runs = np.diff(np.append(black, n))-1
    assert black[0] == 0
    print("odd-prime gaps, last prime", n, 3+2*int(g.sum()))
    print("longest zero run, previous black", int(runs.max()), black[runs == runs.max()])
    assert runs.max() == 24 and black[runs == 24].tolist() == [1451838]
    start = 253
    assert black[black < start][-1] == 250
    # Only these small cones are evaluated all the way down to their walls.
    initial = true_rows(g[:start].tolist())
    assert all(a[0] == w[t] for t, a in enumerate(initial))

    # One common row, followed by one-step tests for the next row.
    x = g
    for _ in range(228):
        x = np.abs(np.diff(x))
    assert x.max() == 4
    high = np.flatnonzero(x == 4)
    assert high.tolist() == [10655280]
    j = high[0]
    assert min(x[j-1], x[j+1]) > 0
    assert x[24:26].tolist() == [0, 1]
    print("row 228 histogram", np.bincount(x))
    y = np.abs(np.diff(x))
    assert y.max() == 3 and y[24] == 1
    print("row 229 histogram", np.bincount(y))
    print("certified depths", start, "through", n-1)


if __name__ == "__main__":
    controls()
    prime_certificate()
