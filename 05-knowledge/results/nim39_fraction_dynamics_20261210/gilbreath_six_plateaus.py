"""Finite search for long forced mod-three strips with an actual 4 -> 3 hinge."""
from argparse import ArgumentParser

import numpy as np


def scan(limit):
    odd = np.ones((limit + 1)//2, dtype=bool)
    odd[0] = False
    for i in range(1, (int(limit**0.5)+1)//2):
        if odd[i]:
            p = 2*i + 1
            odd[p*p//2::p] = False
    q = 2*np.flatnonzero(odd) + 1
    row = np.diff(q)//2
    # Source height and position follow the actual strict winner. Zeros have
    # no winning source and can never be the winner feeding a positive child.
    src = np.arange(len(row))
    best = {}
    drop = {}
    controls = (5, 6, 7)
    depth = 0
    while len(row) and row.max() >= 2:
        for s in controls:
            hits = np.flatnonzero((row >= 2) & ((q[src+1] - q[src]) == 2*s))
            if len(hits):
                x = hits[0]
                best[s] = tuple(map(int, (depth, x, src[x], q[src[x]], row[x])))
        a, b = row[:-1], row[1:]
        win = a > b
        src = np.where(win, src[:-1], src[1:])
        hinge = ((a == 4) & (b == 1)) | ((a == 1) & (b == 4))
        if np.any(hinge):
            stops = np.flatnonzero(row % 3 != 1)
            ends = np.append(stops, len(row))
            starts = np.insert(stops+1, 0, 0)
            for s in (*controls, 0):
                ok = hinge if s == 0 else hinge & ((q[src+1] - q[src]) == 2*s)
                at = np.flatnonzero(ok)
                if not len(at):
                    continue
                which = np.searchsorted(stops, at)
                lens = ends[which] - starts[which]
                k = lens.argmax()
                i, j = starts[which[k]], ends[which[k]]
                if s not in drop or drop[s][0] < lens[k]:
                    drop[s] = tuple(map(int, (lens[k], depth, i, j, at[k],
                                                src[at[k]], q[i], q[j+depth])))
        row = np.abs(a-b)
        depth += 1
    print("prime count (odd), last prime, first cold depth", len(q), q[-1], depth)
    print("deepest orange by seed (depth,x,source index,source prime,half-height)", best)
    print("longest 1 mod 3 run with (4,1) in either order, 0 = any seed")
    print("(length,depth,first,stop,hinge,source index,prime interval ends)", drop)
    return best, drop


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--limit", type=int, default=10**7)
    args = parser.parse_args()
    scan(args.limit)
