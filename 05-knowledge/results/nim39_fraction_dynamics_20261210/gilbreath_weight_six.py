"""Exact probes for the retimed four-payment countermodel. Requires NumPy."""
from itertools import product
from random import Random

import numpy as np


def encode(m, choices):
    """Return compressed tape, prescribed column, and lattice spacing."""
    s = 2**m - 1
    q = max(8, 1 << (m - 1).bit_length())
    driver = [1]
    assert len(choices) == (s - 2) // 3
    for b in choices:
        driver.extend([b, 0, b])
    driver.extend([0] * ((s - 2) % 3) + [1, 1])
    z = np.array(driver, dtype=np.int16)
    # Submask sums in the binary Pascal transform.
    for bit in range(m):
        pairs = z.reshape(-1, 2 << bit)
        pairs[:, 1 << bit:] ^= pairs[:, :1 << bit]
    return np.r_[1, 2, 1 + 3*z].astype(np.int16), driver, q


def integrate(w, bound):
    out = np.empty(len(w)+1, dtype=np.int16)
    val = out[0] = 1
    for i, x in enumerate(w):
        val += int(x) if val <= bound else -int(x)
        out[i+1] = val
    assert min(out) >= 1 and max(out) <= 2*bound
    return out


def build(w, q):
    base = np.zeros((len(w)-1)*q + 1, dtype=np.int16)
    base[::q] = w
    return integrate(integrate(base, 4), 8)


def follow(rows, x):
    paid, directions = [], []
    for t in reversed(range(1, len(rows))):
        row = rows[t-1]
        a, b = int(row[x]), int(row[x+1])
        assert a != b and abs(a-b) == rows[t][x]
        if min(a, b):
            paid.append((t, min(a, b)))
        directions.append(int(a < b))
        x += int(a < b)
    return x, paid[::-1], directions[::-1]


def run_weight(n):
    return (n ^ (n << 1)).bit_count()//2


def check(m, choices):
    word, driver, q = encode(m, choices)
    g = build(word, q)
    n = len(g) - 1
    s = 2**m - 1
    assert n == (s+2)*q + 2
    rows = [g]
    for _ in range(n):
        rows.append(np.abs(np.diff(rows[-1])))
    wall = [int(row[0]) for row in rows]
    assert wall[-1] == 2 and max(wall[:-1]) == 1
    assert n - 1 - wall[:-1][::-1].index(1) == n-q-1
    x, payments, path = follow(rows, 0)
    assert [t for t, _ in payments] == [1, 2, q+2, (s+1)*q+2]
    assert sum(run_weight(t) for t, _ in payments) == 6
    assert payments[-1][1] == payments[-2][1] == 1
    assert int(g[x]) == 2 + sum(a for _, a in payments)
    compressed = [word]
    for t in range(s):
        compressed.append(np.abs(np.diff(compressed[-1])))
        actual = rows[2+(t+1)*q]
        assert np.array_equal(actual[::q], compressed[-1])
        assert compressed[-1][2] == 3*driver[t+1]
    _, cost, directions = follow(compressed, 2)
    assert cost == [(1, 1)]
    assert path[2:2+s*q] == [bit for bit in directions for _ in range(q)]
    turns = sum(a != b for a, b in zip(directions[1:], directions[2:]))
    return turns, x, int(g[x]), int(np.count_nonzero(compressed[1][2:]))


def binary_rank(rows):
    pivots = {}
    for v in rows:
        while v:
            j = v.bit_length()-1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def block_rank(z, width):
    z = z[:len(z)//width*width].reshape(-1, width)
    return binary_rank(int.from_bytes(row.tobytes(), "little")
                       for row in np.packbits(z[:-1] ^ z[1:], axis=1))


def main():
    for m in (3, 4, 5):
        data = [check(m, c) for c in product((0, 1), repeat=(2**m-3)//3)]
        print(m, "all words", len(data), "maximum interior turns", max(data)[0])
    rng = Random(61039)
    for m in (7, 8, 9, 10):
        choices = [rng.randrange(2) for _ in range((2**m-3)//3)]
        result = check(m, choices)
        w, _, q = encode(m, choices)
        g = build(w, q)
        labels = np.r_[1, 1 + np.cumsum(g)] % 2
        width = q * 2**(m//2)
        rank = block_rank(labels, width)
        print(m, "depth", len(g)-1, "turns/source/height/switches", result,
              "rank", rank, "width", width)


if __name__ == "__main__":
    main()
