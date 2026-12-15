"""A minimum-source first failure with one exceptionally inexpensive switch."""
from random import Random

import numpy as np

from gilbreath_weight_six import encode, follow, run_weight


def compress(m, seed):
    rng = Random(seed)
    if seed == 61039 and m == 10:
        # Use exactly the fourth seeded tape from gilbreath_single_cheap_switch.
        for k in (7, 8, 9):
            for _ in range((2**k-3)//3):
                rng.randrange(2)
    for _ in range(100):
        w, _, _ = encode(m, [rng.randrange(2) for _ in range((2**m-3)//3)])
        short = [w]
        for _ in range(len(w)-1):
            short.append(np.abs(np.diff(short[-1])))
        j, _, route = follow(short[:-2], 2)
        n1 = int(np.count_nonzero(w[2:j] == 1))
        if n1 >= 7:
            break
    assert n1 >= 7
    shift = int(n1 % 2 == 0)
    if shift:
        p = sum(int(row[0]) for row in short[:-1]) % 2
        w = np.r_[p, w]
    return w, j+shift, route[0], shift


def make_base(w, j, left, q):
    ones = [i for i in range(2, j) if w[i] == 1]
    assert len(ones) >= 7 and sum(w[1:j]) % 2 == 1
    levels = {1: 2*int(w[1]), j: 8 if left else 0}
    levels[ones[0]] = 2
    if left:
        levels[ones[-1]] = 0
    else:
        levels.update(zip(ones[-3:], [4, 6, 8]))
        levels[j+1] = 2
    base = [int(w[0])]
    c = 0
    for i in range(1, len(w)):
        new = levels.get(i, c)
        base.extend([c]*(q-1))
        assert abs(new-c) in (0, 2*w[i])
        base.append(c+int(w[i]) if c == new else (c+new)//2)
        c = new
    return np.array(base, dtype=np.int64), q*ones[1]


def extend(row, out, start, end, direction, binary=0, positive=False, tall=False):
    val = int(out[start])
    bound = int(tall) if tall else int(row.max())
    for i in range(start, end, direction):
        step = int(row[min(i, i+direction)])
        if binary and i <= binary:
            assert step <= 1
            val = val-step if val > int(positive) else val+step
        else:
            ceiling = 2*bound if tall else step
            val += step if val <= ceiling else -step
        out[i+direction] = val


def initial_bridge(row, mid, lo, hi, q):
    out = np.zeros(len(row)+1, dtype=np.int64)
    out[0] = 1-row[0]
    out[1:q+1] = 1
    extend(row, out, hi+1, len(row), 1)
    extend(row, out, lo, mid+q, -1)
    extend(row, out, q, mid-q+1, 1)
    begin, end = mid-q+1, mid+q
    # Two long strings of twos around a three join opposite parity phases.
    layers = [{int(out[begin]): None}]
    for h in row[begin:end]:
        layers.append({x+d: x for x in layers[-1]
                       for d in [-int(h), int(h)] if 1 <= x+d <= 36})
    for i in range(end, begin, -1):
        out[i-1] = layers[i-begin][int(out[i])]
    assert np.array_equal(np.abs(np.diff(out)), row)
    return out


def generate(m, seed, q, r, tall=False):
    assert q >= 32 and q > 2*r and r >= 4 and not (q & (q-1) or r & (r-1))
    w, j, left, shift = compress(m, seed)
    row, mid = make_base(w, j, left, q)
    start = (j-left)*q
    lo, hi = start+1, start+q-1
    assert not row[lo:hi+1].any()
    sparse = np.zeros_like(row)
    sparse[::q] = w
    assert np.array_equal(np.abs(np.diff(row)), np.abs(np.diff(sparse)))
    row = initial_bridge(row, mid, lo, hi, q)
    hi += 1
    assert row[hi+1 if left else lo-1] == 4
    def threshold(t):
        return 12 * 3**(r-1-t) if tall else 0

    boundary = q
    for t in range(r-2, 1, -1):
        out = np.zeros(len(row)+1, dtype=np.int64)
        extend(row, out, lo, 0, -1, binary=boundary, tall=threshold(t))
        extend(row, out, hi+1, len(row), 1, tall=threshold(t))
        assert np.array_equal(np.abs(np.diff(out)), row)
        boundary = int(np.flatnonzero(out > 1)[0])-1
        assert boundary > 0
        row, hi = out, hi+1
    z = hi+1 if left else lo-1
    assert row[z] == 4
    for a, b, triple in [(1, 5, [2, 1, 6]), (5, 1, [1, 6, 5])]:
        v = np.zeros(len(row)+1, dtype=np.int64)
        v[z:z+2] = a, b
        extend(row, v, z, 0, -1, binary=boundary, tall=threshold(1))
        extend(row, v, z+1, len(row), 1, tall=threshold(1))
        p = int(np.flatnonzero(v > 1)[0])-1
        assert p > 0
        g = np.zeros(len(v)+1, dtype=np.int64)
        g[z:z+3] = triple
        extend(v, g, z, 0, -1, int(p), positive=True, tall=threshold(0))
        extend(v, g, z+2, len(v), 1, tall=threshold(0))
        if g[0] == 1:
            assert np.array_equal(np.abs(np.diff(g)), v)
            assert np.array_equal(np.abs(np.diff(v)), row)
            return g, w, shift, start
    raise AssertionError("not enough prefix for the final parity adjustment")


def probe(m, seed, q, r, direct=False, tall=False):
    g, w, shift, start = generate(m, seed, q, r, tall)
    assert min(g) >= 1
    n = len(g)-1
    assert n == r + (2**m + 1 + shift)*q
    rows = [g.astype(np.int32)]
    for _ in range(n if direct else r+1):
        rows.append(np.abs(np.diff(rows[-1])))
    assert max(int(row[0]) for row in rows[:-1]) <= 1
    switches = (np.flatnonzero(np.diff(w)[2+shift:])+2+shift)*q
    # At large sizes certify the later rows on the compressed tape.
    compressed = [w]
    for _ in range(len(w)-1):
        compressed.append(np.abs(np.diff(compressed[-1])))
    assert max(int(row[0]) for row in compressed[:-1]) <= 1
    assert compressed[-1][0] == 2
    _, cpay, directions = follow(compressed, 0)
    assert cpay == [(1, 1), (2**m, 1)]
    assert start == q*sum(directions[1:])
    assert sum(run_weight(t) for t in [1, 2, r+q, r+(2**m)*q]) == 6
    if direct:
        assert np.array_equal(switches, np.flatnonzero(rows[r+q][(2+shift)*q:])+(2+shift)*q)
    for i in switches:
        face = i if w[i//q] == 4 else i+q-1
        x, cost, _ = follow(rows[:r+2], int(face))
        if i == start:
            assert cost == [(1, 1), (2, 1)] and g[x] == 6
        else:
            assert [t for t, _ in cost] == list(range(1, r+2))
    if direct:
        assert rows[-1][0] == 2
        x, costs, _ = follow(rows, 0)
        assert [t for t, _ in costs] == [1, 2, r+q, r+(2**m)*q]
        assert g[x] == 6 and sum(run_weight(t) for t, _ in costs) == 6
    print(m, q, r, "depth", n, "shift", shift, "switches", len(switches),
          "chosen", start, "max", max(g), "wall" if direct else "through input faces")


if __name__ == "__main__":
    for seed in (3, 8, 17, 61):
        probe(6, seed, 128, 4, True)
    probe(8, 61039, 256, 4)
    probe(6, 19, 4096, 8)
    probe(10, 61039, 256, 4)
    probe(10, 61039, 2048, 8)
    probe(6, 19, 8192, 4, tall=True)
