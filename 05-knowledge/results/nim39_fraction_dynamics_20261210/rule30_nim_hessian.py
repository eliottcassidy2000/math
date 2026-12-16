"""Local Nim Hessians and a global sign-matrix certificate. Python 3.10+, NumPy."""
import hashlib
import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("Nim certificate failure")


def local_counts(bits, left, right):
    """Each unordered pair of flips on each axis, each origin, no coincidences."""
    size = len(bits)
    k = size.bit_length() - 1
    require(size == 1 << k and not set(left).intersection(right))
    packed = int.from_bytes(np.packbits(bits, bitorder="little"), "little")
    masks = []
    for i in range(k):
        if i < 3:
            masks.append(((1 << size)-1) // ((1 << (1 << i))+1))
        else:
            half = 1 << (i-3)
            masks.append(int.from_bytes((b"\xff"*half + bytes(half)) * (1 << (k-i-1)), "little"))

    def flip(f, i):
        shift = 1 << i
        diff = ((f >> shift) ^ f) & masks[i]
        return f ^ diff ^ (diff << shift)

    minus = 0
    for i, j in combinations(left, 2):
        g = packed ^ flip(flip(packed, i), j)
        for pos, a in enumerate(right):
            h = flip(g, a)
            for b in right[pos+1:]:
                minus += (g ^ flip(h, b)).bit_count()
    total = size * math.comb(len(left), 2) * math.comb(len(right), 2)
    full = size * len(left)**2 * len(right)**2
    if k <= 10:
        direct = 0
        for t in range(size):
            h = np.array([[1 - 2 * int(bits[t ^ (1 << i) ^ (1 << j)]) for j in right]
                          for i in left], dtype=np.int64)
            direct += int(np.sum((h @ h.T)**2))
        require(direct == full - 8*minus)
    return minus, total, full - 8*minus, full


def spread(n):
    a = np.arange(n, dtype=np.int64)
    return sum(((a >> i) & 1) << (2*i) for i in range(n.bit_length()))


def gram_certificate(bits):
    """The candidate factor is proposed in floating point. Verify with integers."""
    m, n, bound, scale = 2048, 4096, 11940, 1 << 18
    addresses = 2*spread(m)[:, None] + spread(n)
    signs = 1 - 2*bits[addresses].astype(np.int64)
    gram = signs @ signs.T
    require(int(np.sum(gram**2)) == 51508064056)
    eye = np.eye(m, dtype=np.int64)
    chol = np.linalg.cholesky((bound-1)*eye - gram)
    raw = np.rint(scale*chol)
    require(np.all(np.abs(raw) <= 1 << 25))
    factor = raw.astype(np.int64)
    residual = (bound*eye - gram)*scale**2 - factor @ factor.T
    # Dot products fit below 2^62. Check before the absolute row sums.
    require(np.max(np.abs(residual)) < 1 << 49)
    gap = 2*residual.diagonal() - np.abs(residual).sum(axis=1)
    require(np.min(gap) > 0)
    print("Gram upper", bound, "residual margin", int(np.min(gap)),
          "errors >=", (m*n - math.isqrt(bound*m*n) + 1)//2)


def main():
    data = Path(sys.argv[1]).read_bytes()
    require(hashlib.sha256(data).hexdigest() ==
            "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    bits = np.frombuffer(data, dtype=np.uint8)
    require(len(bits) == 1 << 23 and bits.max() == 1)
    for k in range(6, 24):
        for kind, left, right in (
            ("interleaved", range(1, k, 2), range(0, k, 2)),
            ("ends", range(k//3), range(k-k//3, k)),
        ):
            out = local_counts(bits[:1 << k], left, right)
            print(k, kind, *out, flush=True)
            if k == 23 and kind == "interleaved":
                require(out[:2] == (15225184688, 30450647040))
    gram_certificate(bits)


if __name__ == "__main__":
    main()
