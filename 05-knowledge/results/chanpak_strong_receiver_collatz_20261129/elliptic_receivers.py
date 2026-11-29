"""All P_11 induced subtournaments with one transitive block at a root.

Pass the two prior replay files: unit_receivers.cpp output and receiver_cycles.py output.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
import sys

P = 11
SQ = {i*i % P for i in range(1,P)}
TARGET = 2**60 * (2**61-1)
LIMIT = 1 << (P-1)


def wins(a,b):
    return (b-a)%P in SQ


def vertices(mask):
    return [i for i in range(1,P) if mask & (1 << (i-1))]


def submasks(s):
    yield s
    t = s
    while t:
        t = (t-1)&s
        yield t


def addto(dest, src, shift=0):
    if len(dest)<len(src)+shift:
        dest.extend([0]*(len(src)+shift-len(dest)))
    for i,x in enumerate(src,shift):
        dest[i] += x


def path_profiles():
    # X[S,i] = words ending at singleton i, Z[S] = words ending at cluster.
    # Powers count runs assigned to the cluster at digit zero.
    f, x, z = [[] for m in range(LIMIT)], [{} for m in range(LIMIT)], [[] for m in range(LIMIT)]
    f[0] = z[0] = [0,1]
    into = [{} for m in range(LIMIT)]
    excursions = [0]*LIMIT
    for m in range(1,LIMIT):
        for i in vertices(m):
            prev = m ^ (1 << (i-1))
            a = [int(not prev)]
            if wins(0,i):
                addto(a,z[prev])
            q = int(not prev and wins(0,i))
            for j,poly in x[prev].items():
                if wins(j,i):
                    addto(a,poly)
                    q += into[prev][j]
            into[m][i], x[m][i] = q,a
            if wins(i,0):
                excursions[m] += q
                addto(z[m],a,1)
            addto(f[m],a)
        addto(f[m],z[m])
    # Multiply in the algebra of disjoint labeled sets, where one factor is one path.
    levels = [None, f]
    for _ in range(2,7):
        before = levels[-1]
        layer = [[] for _ in range(LIMIT)]
        for m in range(LIMIT):
            for u in submasks(m):
                for i,a in enumerate(f[u]):
                    if a:
                        addto(layer[m],[a*b for b in before[m^u]],i)
        levels.append(layer)
    cyc = [[0]*LIMIT,excursions]
    for k in range(2,6):
        cyc.append([sum(excursions[u]*cyc[k-1][m^u] for u in submasks(m)) for m in range(LIMIT)])
    return levels,cyc


@cache
def onto(n,r):
    if r==0 or n==0:
        return int(n==r)
    return r*(onto(n-1,r)+onto(n-1,r-1))


def receiver_tables():
    levels,cyc = path_profiles()
    members = []
    for mask in range(1,LIMIT):
        v = [0]+vertices(mask)
        reach = {0}
        for _ in v:
            reach |= {i for i in v if any(wins(j,i) for j in reach)}
        if set(v)!=reach:
            continue
        reach = {0}
        for _ in v:
            reach |= {i for i in v if any(wins(i,j) for j in reach)}
        if set(v)!=reach:
            continue
        tris = [set(t) for t in combinations(v,3) if all(sum(wins(i,j) for j in t)==1 for i in t)]
        feedback_ok = all(any(tri.isdisjoint(pair) for tri in tris) for pair in combinations(v[1:],2))
        members.append((mask,feedback_ok))
    return levels,cyc,members


def run(profiles_path,candidates_path):
    profiles = {}
    for line in Path(profiles_path).read_text().splitlines():
        f=line.split()
        if f and f[0]=='profile':
            v=list(map(int,f[1:]))
            profiles[tuple(v[:4])] = [v[4:10],v[10:16]]
    candidates = []
    for line in Path(candidates_path).read_text().splitlines():
        v=line.split()
        if v and v[0]=='open':
            candidates.append((tuple(map(int,v[1:5])),int(v[5]),int(v[6]),int(v[10]),int(v[12])))
    levels,cyc,members = receiver_tables()
    @cache
    def eval_size(mask,n):
        size = n-mask.bit_count()
        f = tuple(sum(a*onto(size,i) for i,a in enumerate(levels[r][mask])) for r in range(1,7))
        cycles = sum(cyc[r][mask]//r * onto(size,r) for r in range(1,6))
        return f,cycles
    counts = Counter()
    closest = None
    all_satisfied = []
    for key,n,sign,residue,modulus in candidates:
        eligible = 0
        a,b = profiles[key]
        for mask,feedback_ok in members:
            counts['strong'] += 1
            fs,cs = eval_size(mask,n)
            if cs%modulus != residue:
                continue
            counts['residue'] += 1
            if not feedback_ok or gcd(*fs)!=1:
                continue
            eligible += 1
            counts['all'] += 1
            lower, upper = (sum(c*x for c,x in zip(fs,row)) for row in (a,b))
            score = max(abs(lower-TARGET+sign),abs(upper-TARGET-sign))
            record = (score,key,n,sign,mask,cs,lower,upper)
            if closest is None or record < closest:
                closest = record
            if score==0:
                counts['hit'] += 1
        all_satisfied.append((key,n,sign,residue,modulus,eligible))
    print('labeled strong digit masks',len(members),'feedback admissible',sum(b for _,b in members))
    for forced in [True,False]:
        rows=[r for r in all_satisfied if bool(r[3])==forced]
        print('nonzero residue', forced,'cases',len(rows),'with candidates',sum(x[-1]>0 for x in rows),
              'eligible range',min(x[-1] for x in rows),max(x[-1] for x in rows))
    print('tests',dict(counts))
    print('closest radius, chart, n, sign, mask, cycles, two heights',closest)
    return closest


if __name__ == '__main__':
    run(*sys.argv[1:])
