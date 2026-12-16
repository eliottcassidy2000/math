"""Exact collision and rectangle tests. Python 3.10+, NumPy."""
import hashlib
from pathlib import Path
import sys
import numpy as np
from rule30_nim_hessian import local_counts


def require(ok):
    if not ok:
        raise ArithmeticError("pivot failure")


def pivots(columns, dates=32):
    seen = {}
    for t in range(dates):
        row = sum(((x >> t) & 1) << i for i, x in enumerate(columns))
        while row:
            j = row.bit_length()-1
            if j not in seen:
                seen[j] = row
                yield t
                break
            row ^= seen[j]


def distance(columns):
    word, best, count = 0, 33, 0
    for i in range(1, 1 << len(columns)):
        word ^= columns[(i & -i).bit_length()-1]
        weight = word.bit_count()
        if weight < best:
            best, count = weight, 1
        elif weight == best:
            count += 1
    return best, count


def main():
    data = Path(sys.argv[1]).read_bytes()
    require(len(data) == (1 << 24)+32 and max(data) == 1)
    require(hashlib.sha256(data).hexdigest() ==
            "a442930e1399646559714be93c0bd6d803cbce84c5b712157aa2bb7235130837")
    require(hashlib.sha256(data[:1 << 23]).hexdigest() ==
            "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    B = [sum((data[t] ^ data[t+(1 << i)]) << t for t in range(32))
         for i in range(25)]
    E = [0]*25
    a = 1
    for t in range(32):
        require((a >> t) & 1 == data[t])
        for i in range(5):
            h = 1 << i
            if t >= h:
                E[i] |= (((a >> (t+h)) ^ (a >> (t-h))) & 1) << t
        a ^= (a << 1) | (a << 2)
    C = [x ^ y for x, y in zip(B, E)]
    require(list(pivots(B[5:])) == list(range(20)))
    require(list(pivots(B[4:])) == list(range(20))+[21])
    require(E[4] & ((1 << 23)-1) == 0)
    require(list(pivots(B)) == list(range(24))+[26])
    require(list(pivots(E[:5]+C)) == list(range(29))+[30])
    print("rank 20 on 0:20, 21 using 21, joint 30 on 0:29 plus 30")
    for start in [5, 4, 0]:
        print(25-start, "columns min weight, multiplicity", distance(C[start:]))
    excess = {}
    for start in range(25):
        for stop in range(start+1, 26):
            if stop-start > 1 << start:
                continue
            span = list(pivots(B[start:stop], min(32, 1 << start)))
            if len(span) < stop-start:
                print("no full rank", start, stop)
            else:
                delay = span[-1]+1-len(span)
                excess[delay] = excess.get(delay, 0)+1
    print("full-rank date surplus", sorted(excess.items()))
    bits = np.frombuffer(data, dtype=np.uint8)[:1 << 24]
    print("ones at width 24", bits.sum())
    for d in range(1, 7):
        i, j, k, l = range(4, 4+4*d, d)
        minus, total, _, _ = local_counts(bits, [i, j], [k, l])
        paired = 0
        for start in range(0, len(bits), 1 << 19):
            x = np.arange(start, start+(1 << 19), dtype=np.int32)
            x = x[(((x >> i) ^ (x >> j)) & 1) == 0]
            paired += int((bits[x ^ (1 << i) ^ (1 << k)]
                           ^ bits[x ^ (1 << j) ^ (1 << k)]
                           ^ bits[x ^ (1 << i) ^ (1 << l)]
                           ^ bits[x ^ (1 << j) ^ (1 << l)]).sum())
        print("spacing", d, "negative", minus, "excess", total-2*minus,
              "negative with row swap", paired)
    for tag, low, high in (("interleaved", range(1, 24, 2), range(0, 24, 2)),
                           ("ends", range(8), range(16, 24))):
        minus, total, corrected, full = local_counts(bits, low, high)
        print(tag, "negative", minus, "tests", total, "excess", total-2*minus,
              "eta", corrected, full, flush=True)


if __name__ == "__main__":
    main()
