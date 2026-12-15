"""Exact finite tests on the single-seed center. Use the binary from eight_rule30.cpp."""
import hashlib
from pathlib import Path
import sys
import numpy as np


def check(condition):
    if not condition:
        raise ArithmeticError("failed check")


def rank(rows):
    pivots = {}
    for row in np.packbits(rows, axis=1, bitorder="little"):
        x = int.from_bytes(row.tobytes(), "little")
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def itinerary(seed, size):
    code = 0
    for i in range(size):
        code |= (seed & 1) << i
        seed = (3*seed + 1)//2 if seed & 1 else seed//2
    return seed, code


def walsh(x, w):
    # Row r sees the eight children at residues r + j*w, 0 <= j < 8.
    blocks = x.reshape(-1, 8, w).transpose(2, 0, 1)
    words = np.packbits(blocks, axis=2, bitorder="little")[:, :, 0]
    indexes = words + 256*np.arange(w)[:, None]
    z = np.bincount(indexes.ravel(), minlength=256*w).reshape(w, 256)
    m = words.shape[1]
    for i in range(8):
        y = z.reshape(-1, 2, 1 << i)
        plus = y[:, 0] + y[:, 1]
        y[:, 1] = y[:, 0] - y[:, 1]
        y[:, 0] = plus
    check(np.all(z[:, 0] == m))
    r, offset = np.unravel_index(abs(z[:, 1:]).argmax(), (w, 255))
    mask = int(offset)+1
    # Direct check of the extremizing mask, outside the transform.
    parity = np.bitwise_xor.reduce(blocks[r][:, [j for j in range(8) if mask >> j & 1]],
                                   axis=1)
    check(int(z[r, mask]) == m - 2*int(parity.sum()))
    margin = (m - abs(int(z[r, mask])))//2
    return m, margin, int(r), mask


def signatures(x):
    # Append all binary strings of lengths 0..4 after each positive high part.
    count = len(x)//16
    high = np.zeros(count, dtype=np.uint32)
    for d in range(5):
        for r in range(1 << d):
            high = (high << 1) | x[r:count*(1 << d):1 << d]
    # Append m=1..31 encoded low digit first to every raw low part.
    low = []
    for d in range(19):
        w = 1 << d
        y = x[w:32*w].reshape(31, w)
        sig = np.zeros(w, dtype=np.uint32)
        for row in y:
            sig = (sig << 1) | row
        low.append(sig)
    counts = (len(np.unique(high[1:])), len(np.unique(np.concatenate(low))),
              len(np.unique(np.concatenate(low[::3]))))
    check(counts == (524231, 524220, 299569))
    print("MSB, LSB, radix-eight kernel", *counts)


def terminal(raw):
    # Independent of the C++ Z algorithm. Search the preceding text for a
    # second occurrence of a suffix, allowing overlap but not equal end.
    lo, hi = 0, len(raw)
    end = len(raw)-1
    while hi-lo > 1:
        k = (hi+lo)//2
        if raw.find(raw[-k:], 0, end) >= 0:
            lo = k
        else:
            hi = k
    p = len(raw)-lo-raw.rfind(raw[-lo:], 0, end) if lo else 1
    return lo, p, len(raw)-lo-p, len(raw)-lo


def main():
    data = Path(sys.argv[1]).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    check(digest == "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    print("sha256", digest)
    x = np.frombuffer(data, dtype=np.uint8)
    check(len(x) == 1 << 23 and x.max() <= 1)
    check(int(x[:1 << 22].sum()) == 2097861)
    live = {0}
    for t in range(1024):
        check(int(x[t]) == (0 in live))
        live = {i for i in range(-t-1, t+2)
                if (i-1 in live) != (i in live or i+1 in live)}
    # Hostile controls: period 3, constant children and duplicate rows.
    check(terminal(bytes([1, 1, 0]*16)) == (45, 3, 0, 3))
    check(walsh(np.ones(256, dtype=np.uint8), 1)[1] == 0)
    check(rank(np.ones((3, 4), dtype=np.uint8)) == 1)
    for n in range(1, 257):
        direct = min((n - k, p) for p in range(1, n+1) for k in range(n-p+1)
                     if data[n-k:n] == data[n-p-k:n-p])
        _, p, _, cost = terminal(data[:n])
        check((cost, p) == direct)
    check(terminal(data) == (24, 7576141, 812443, 8388584))
    check(int(x.sum()) == 4196147)
    for d in (15, 18, 21, 22, 23):
        n = 1 << d
        print(n, int(x[:n].sum()), *terminal(data[:n]))
    print("width, samples, min minority, residue, mask")
    for d in range(6):
        w = 8**d
        stats = walsh(x, w)
        check(stats[1] == [523069, 64952, 7897, 925, 90, 2][d])
        print(w, *stats)
        if d <= 3:
            periodic = (np.arange(w*8*9) % 9 == 0).astype(np.uint8)
            check(walsh(periodic, w)[1] == 1)
        for r in range(w):
            t, code = itinerary(r, 3*d)
            mul = 3**bin(code).count("1")
            check(len({itinerary(t + j*mul, 3)[1] for j in range(8)}) == 8)
    signatures(x)
    print("width, rows, rank")
    for d in range(1, 6):
        w = 8**d
        rows = x.reshape(-1, w)[1:]
        value = rank(rows)
        check(value == min(w, len(rows)))
        print(w, len(rows), value)


if __name__ == "__main__":
    main()
