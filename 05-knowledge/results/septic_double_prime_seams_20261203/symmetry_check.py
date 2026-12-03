"""All rooted self-converse quotients that can reach the first dihedral prime."""
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path
from tournaments_check import hamilton, inflate, seven, strong

limit = 8069
profile = (25,234,954,2160,2880,2160,720)


def root_value(rows):
    # DP on ordered outside vertices, inserting zero or one module marker in
    # each compatible gap. A polynomial coefficient records the number of runs.
    r = len(rows)-1
    full = (1 << r)-1
    kmax = r//2+1
    dp = [[None]*r for _ in range(full+1)]
    for i in range(r):
        poly = [0]*(kmax+1)
        poly[0],poly[1] = 1, rows[0] >> (i+1) & 1
        dp[1<<i][i] = poly
    for mask in range(1,full+1):
        if mask & (mask-1) == 0:
            continue
        for j in range(r):
            if not (mask >> j & 1):
                continue
            rest = mask ^ (1<<j)
            out = [0]*(kmax+1)
            for i, src in enumerate(dp[rest]):
                if src is None:
                    continue
                if rows[i+1] >> (j+1) & 1:
                    for k in range(kmax+1):
                        out[k] += src[k]
                if rows[i+1] & 1 and rows[0] >> (j+1) & 1:
                    for k in range(1,kmax+1):
                        out[k] += src[k-1]
            dp[mask][j] = out
    return sum(weight*(p[k]+(p[k-1] if rows[j+1] & 1 else 0))
               for j,p in enumerate(dp[full])
               for k,weight in enumerate(profile[:kmax],1))


def shrink(bits, kept):
    return sum(((bits>>source)&1)<<target for target,source in enumerate(kept))


def folded(m):
    off = list(combinations(range(m),2))
    sym = [(i,j) for i in range(m) for j in range(i,m)]
    if m < 5:
        types = range(1<<len(off))
    else:
        path = Path(__file__).resolve().parents[3]/"session212/cycle-levels/classes5.rows"
        first_halves = [list(map(int,line.split())) for line in path.read_text().splitlines()]
        assert len(first_halves)==12
        types = [sum((rows[i]>>j&1)<<k for k,(i,j) in enumerate(off)) for rows in first_halves]
    return off, sym, types


def restore(m, off, sym, a, b):
    rows = [0]*(2*m+1)
    def arc(i,j,fwd=True):
        if not fwd:
            i,j=j,i
        rows[i] |= 1<<j
    for i in range(m):
        arc(0,2*i+1)
        arc(2*i+2,0)
    for k,(i,j) in enumerate(off):
        forward = (a>>k)&1
        arc(2*i+1,2*j+1,forward)
        arc(2*i+2,2*j+2,not forward)
    for k,(i,j) in enumerate(sym):
        forward = (b>>k)&1
        arc(2*i+1,2*j+2,forward)
        if i!=j:
            arc(2*j+1,2*i+2,forward)
    return rows


def scan():
    previous = {(0,0)}
    expected = [{309},{1161,4473,4573,4857,5325,8069},{2781,4569},{7725},set()]
    for m in range(1,6):
        off,sym,types = folded(m)
        # Choose one sign per transposed pair by the orientation at the root.
        # Restrict BOTH matrices by deleting the same pair label.
        aproj = [[shrink(a,[k for k,ij in enumerate(off) if i not in ij])
                  for a in range(1<<len(off))] for i in range(m)]
        bproj = [[shrink(b,[k for k,ij in enumerate(sym) if i not in ij])
                  for b in range(1<<len(sym))] for i in range(m)]
        survivors = set()
        values = set()
        checked = 0
        for a in types:
            for b in range(1<<len(sym)):
                if not all((aproj[i][a],bproj[i][b]) in previous for i in range(m)):
                    continue
                checked += 1
                rows = restore(m,off,sym,a,b)
                q = root_value(rows)
                if q <= limit:
                    survivors.add((a,b))
                    if strong(rows):
                        values.add(q)
        assert values == expected[m-1]
        assert checked == [2,16,512,440,35][m-1]
        print("Quotient order, cases after pruning, strong values:",2*m+1,checked,sorted(values))
        previous = survivors


if __name__ == "__main__":
    scan()
    r = [20,1,10,3,14]
    w = (0,4,3,2,1)
    assert all(((r[i]>>j)^(r[w[i]]>>w[j]))&1 for i,j in combinations(range(5),2))
    assert all(limit%k for k in range(2,isqrt(limit)+1))
    assert root_value(r) == limit and hamilton(inflate(r,seven(0))) == 7*limit
    for mask, expected in [(0,[3,3,2,5,7,5]),(127,[1,1,8,1,8,8])]:
        rows = seven(mask)
        counts = [0]*7
        for word in permutations(range(1,7)):
            if all((rows[a]>>b)&1 for a,b in zip((0,)+word,word)):
                counts[word[-1]] += 1
        assert counts[1:] == expected
    print("First dihedral prime:",limit,"ordinary count",7*limit)
