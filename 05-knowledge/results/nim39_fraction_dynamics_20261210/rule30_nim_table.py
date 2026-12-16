"""Integer checks for RULE30-NIM-TABLE.md, Python 3.10+, standard library."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from sys import argv
import hashlib


def require(ok):
    if not ok:
        raise ArithmeticError("dyadic table failure")


def signs_transform(seq):
    v = list(seq)
    stride = 1
    while stride < len(v):
        for i in range(0, len(v), 2*stride):
            for j in range(i, i+stride):
                v[j], v[j+stride] = v[j]+v[j+stride], v[j]-v[j+stride]
        stride *= 2
    return v


def layers(d):
    # Integral weights. Even dimension gives a factor d/2 for keeping the mask.
    D = d + d % 2
    count = Counter()
    for u in range(1 << D):
        if u.bit_count() == D//2:
            if d != D:
                count[u % (1 << d)] += 1
            else:
                count[u] += d//2
                for i in range(d):
                    if u & (1 << i):
                        count[u ^ (1 << i)] += 1
    coeff = signs_transform([count[u] for u in range(1 << d)])
    require(len({u.bit_count() for u in count}) == 2)
    require((D-1) * max(map(abs, coeff[1:])) <= coeff[0])
    return count, coeff


def verify_samples(bits):
    for d in range(1, 17):
        count, coeff = layers(d)
        if d > 8:
            continue
        for A in range(4):
            size = 1 << d
            f = [1 - 2*b for b in bits[A*size:(A+1)*size]]
            energy = 0
            for x in range(size):
                total = 0
                for mask, w in count.items():
                    t = A*size+x
                    z = 0
                    while mask:
                        step = mask & -mask
                        low = t & ~step
                        z ^= bits[low] ^ bits[low+step]
                        t ^= step
                        mask ^= step
                    total += (1-2*z)*w
                energy += total**2
            require(energy*size == sum((v*w)**2 for v, w in zip(signs_transform(f), coeff)))
    print("two-layer spectra through 16, block energies through 8 at A=0,1,2,3")


def pivot_dates(bits, columns):
    pivots = {}
    for t in range(1024):
        row = sum((bits[t] ^ bits[t+(1 << i)]) << j for j, i in enumerate(columns))
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                if len(pivots) == len(columns):
                    return t
                break
            row ^= pivots[j]
    raise ArithmeticError("rank saturation not reached")


def physical(bits):
    # Position x is bit x+256. No nonzero cell is discarded before age 255.
    rows = [1 << 256]
    for _ in range(255):
        w = rows[-1]
        rows.append((w << 1) ^ (w | (w >> 1)))

    def read(t, x):
        return (rows[t] >> (x+256)) & 1

    @lru_cache(None)
    def current(i, t, x):
        if not i:
            return read(t, x) & read(t, x+1)
        h = 1 << (i-1)
        return (current(i-1, t+h, x) ^ current(i-1, t, x-h)
                ^ current(i-1, t, x) ^ current(i-1, t, x+h))

    for n in range(256):
        t, val = 0, 1
        for i in range(8):
            h = 1 << i
            if n + h < 256:
                require(bits[n] ^ bits[n+h] ==
                        read(n, -h) ^ read(n, h) ^ current(i, n, 0))
            if n & h:
                val ^= current(i, t, 0)
                t += h
        require(t == n and val == bits[n] == read(n, 0))
    print("physical dyadic sums through 255")


if __name__ == "__main__":
    data = Path(argv[1]).read_bytes()
    require(hashlib.sha256(data).hexdigest() ==
            "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    physical(data)
    verify_samples(data)
    for start in range(9):
        end = pivot_dates(data, range(start, 23))
        print("first index", start, "rank", 23-start, "last pivot date", end,
              "collision-only" if end < 1 << start else "mixed")
