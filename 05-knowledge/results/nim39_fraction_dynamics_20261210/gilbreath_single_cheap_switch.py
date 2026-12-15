"""Isolate the one genuinely cheap comparison on a retimed first failure."""
from itertools import product
from random import Random

import numpy as np

from gilbreath_weight_six import build, encode, follow, integrate


def reshape(w, q, j, left):
    """j is the chosen four. 'left' means it beats its left neighbor."""
    assert w[j] == 4 and w[j-1 if left else j+1] == 1
    ones = [i for i in range(2, j) if w[i] == 1]
    assert len(ones) >= 2
    changes = {1: 4, ones[0]: 2 if left else 6, ones[-1]: 0 if left else 8,
               j: 8 if left else 0}
    if not left:
        changes[j+1] = 2
    row = [1]
    c = 0
    for i in range(1, len(w)):
        row.extend([c]*(q-1))
        new = changes.get(i, c)
        assert abs(new-c) in (0, 2*w[i])
        row.append(c+int(w[i]) if c == new else (c+new)//2)
        c = new
    return np.asarray(row, dtype=np.int16)


def probe(m, choices, direct=False):
    w, _, q = encode(m, choices)
    short = [w]
    for _ in range(2**m-1):
        short.append(np.abs(np.diff(short[-1])))
    j, _, route = follow(short, 2)
    if np.count_nonzero(w[2:j] == 1) < 2:
        return None
    left = bool(route[0])
    start = (j-int(left))*q
    row = reshape(w, q, j, left)
    old = build(w, q)
    unchanged = np.abs(np.diff(np.abs(np.diff(old))))
    assert np.all((row-unchanged) % 2 == 0)
    assert np.array_equal(np.abs(np.diff(row)), np.abs(np.diff(unchanged)))
    assert np.count_nonzero(row == 0) == 2*(q-1)
    g = integrate(integrate(row, 12), 24)
    rows = [g]
    for _ in range(len(g)-1 if direct else q+2):
        rows.append(np.abs(np.diff(rows[-1])))
    assert np.array_equal(rows[2], row)
    switches = np.flatnonzero(rows[2+q][2*q:])+2*q
    cheap = []
    for i in switches:
        _, pays, _ = follow(rows[:q+3], int(i))
        times = [t for t, _ in pays]
        if times == [1, 2, q+2]:
            cheap.append(i)
        else:
            assert times == [1, 2, 3, q+2] and pays[2][1] >= 2
    assert cheap == [start]
    if direct:
        assert all(r[0] <= 1 for r in rows[:-1]) and rows[-1][0] == 2
        x, pays, _ = follow(rows, 0)
        assert x in (j*q, j*q+1, j*q+2)
        assert [t for t, _ in pays] == [1, 2, q+2, (1 << m)*q+2]
        print(m, "switches", len(switches), "sole cheap column", start,
              "height", int(g[x]), "payments", pays)
    return left


def main():
    for m in (3, 4, 5):
        data = [probe(m, bits) for bits in product((0, 1), repeat=(2**m-3)//3)]
        print(m, "left/right/outside hypothesis", data.count(True),
              data.count(False), data.count(None))
    rng = Random(61039)
    for m in (7, 8, 9, 10):
        bits = [rng.randrange(2) for _ in range((2**m-3)//3)]
        assert probe(m, bits, direct=True) is not None


if __name__ == "__main__":
    main()
