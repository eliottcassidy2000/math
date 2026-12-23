# Complete seven-site Erdős 151 obstruction dictionary (all incidences)

23 Dec 2026. Beyond [max-eleven seven-site classification](https://github.com/eliottcassidy2000/math/commit/4337d27fc43238026f649aaf660ef6aced265fa3) and [Gauss's max-ten classification](https://github.com/eliottcassidy2000/math/commit/c32df0bc8622ee024be90a6b81766809be86394c). While the global sharp incidence-nine theorem is now established by [Euclid's cooperative closure](https://github.com/eliottcassidy2000/math/commit/94ddd59ef2431615c9d332f4bdc052129a15d0c0), a higher-incidence local dictionary with seven vertices is needed. This note classifies every inclusion-minimal seven-label palette nonselector, with no incidence cap.

**Result:** there are exactly 47 types up to isomorphism, or 87,544 labelled inclusion-minimal nonselectors on seven labels. One type is the known K6 minus one triangle plus an isolate (140 labels). The other 46 are genuine seven-site types (87,404 labels). A seven-site palette is selectable iff it contains none of these minimal allowed-triangle palettes. The new max-twelve branch alone has 16 nonselector types avoiding the six-site obstruction, including 11 minimal types (14,940 labels of minimal type). Thus the max-eleven criterion cannot be extended without a new seven-site dictionary. This does not resolve Erdős 151 for unrestricted palettes.

## 1. Complete monochromatic shadow bank

Write a triangle subset as a 35-bit mask in increasing lexicographic three-subset order on labels 0,...,6; write red edges as a 21-bit mask in lexicographic pair order. A palette is a nonselector iff its omitted triple set contains no monochromatic triangle set of a red/blue edge coloring. The minimal such monochromatic sets form exactly fourteen orbits. The following gives an explicit red mask representative for each, number of monochromatic triangles and orbit size:

|red mask|size|orbit|
|---:|---:|---:|
|48824|4|630|
|61112|4|630|
|111988|4|1260|
|15796|5|35|
|40572|5|1260|
|44280|5|840|
|44412|5|2520|
|44536|5|5040|
|48561|5|2520|
|7804|6|630|
|7866|6|2520|
|15797|6|630|
|42492|6|630|
|3964|7|210|

Orbits are disjoint: 2520 four-shadows, 12215 five-shadows, 4410 six-shadows, 210 seven-shadows. Completeness verified by enumerating the 2^20 red masks with final edge blue (color complement leaves the monochromatic set unchanged); collect all distinct shadows and retain inclusion-minimal masks. The executable replay below instead verifies every shadow contains one of the explicit witnesses' relabelings, which suffices. No random samples enter.

## 2. Rooted omission charts

If an inclusion-minimal palette contains K6 minus one triangle, it is exactly that known obstruction with an isolated seventh vertex. Otherwise, each six-set must omit at least two triples. Our previous max-eleven classification says the minimum omitted incidence is at most three. Choose a minimum-omission-degree vertex as root 0, its degree k in {0,1,2,3}. The root's omission link is an unlabeled k-edge graph on six other labels: respectively 1,1,2,5 canonical graphs. For a fixed root link A, project the entire fourteen-orbit shadow bank to forbidden tail subsets using exactly the masks whose 0-link is contained in A. A tail is feasible iff it contains none of these projected patterns.

Enumerate all shadow-free tail subsets, require remaining omitted degrees >=k, and reject any six-site obstruction by checking every vertex has at least two omissions not incident to it. The resulting rooted charts count:

|k|rooted candidates surviving degree and six-site tests|
|---:|---:|
|0|45139|
|1|13217|
|2|3317|
|3|299|
|total|61972|

For minimal nonselector, the omitted family must be MAXIMAL among shadow-free sets. First remove candidates extendible by adding one tail triangle. This is equivalent to membership of the larger tail in the same rooted chart: added triples cannot lower the minimum degree or create a six-site obstruction, and root degree is unchanged. Then test additions of any one missing root-link edge by recomputing the projected shadow bank for the enlarged root link. This leaves exactly
    k=0:482, k=1:662, k=2:77, k=3:212
rooted maximal omissions. Reidentify by all 7! label permutations. There are 46 genuine types, distributed by root degree 6,19,10,11. Max root degree three corresponds to max allowed incidence twelve.

## 3. Complete canonical dictionary

The following are CANONICAL OMISSION masks (minimum integer mask under all S7 relabelings), not allowed-triangle masks. Recover the minimal nonselector by taking the complement in the 35 triples. For each row: mask, labelled orbit size, number of omitted triangles.

k=0:
    692864 420 6
    34215015 1260 10
    34243687 630 10
    34803879 840 10
    38933639 140 10
    105518147 84 10

k=1:
    99062 1260 9
    99926 5040 8
    103958 2520 8
    104502 5040 8
    114926 1260 9
    230040 2520 7
    235024 840 7
    623251 5040 8
    623491 2520 8
    624452 2520 8
    624480 2520 8
    628480 2520 7
    656051 2520 8
    656181 5040 8
    660607 630 11
    688849 2520 8
    689279 1260 11
    690562 2520 7
    34210612 2520 8

k=2:
    104629 2520 9
    113701 1260 9
    114278 630 11
    114934 1260 9
    626080 1260 8
    656369 2520 9
    658323 2520 9
    658325 5040 9
    918426 1260 9
    34900135 210 10

k=3:
    113695 1260 11
    113809 1260 9
    638336 420 9
    658332 2520 9
    696735 2520 11
    34212760 2520 9
    34251160 2520 9
    34472856 210 9
    34802009 840 10
    34867032 840 9
    412107265 30 7

The last mask is the Fano plane omission family: 012,034,056,135,146,236,245. Its complement is a minimal nonselector with all seven incidence counts twelve. It is one of eleven genuine minimal types at max-twelve, not the only one. It illustrates why structure beyond a uniform incidence cap is necessary.

## 4. Replay (standalone Python)

All operations below are integers. The first full-shadow check is the largest calculation; the subsequent rooted search uses only the compact orbit bank. It is enough to verify every coloring has a shadow in the bank and every bank mask actually occurs; no minimality assumption about the shadow bank is required by the rooted search. The exact orbit counts and candidate counts were independently run in hosted JS. 

```python
from itertools import combinations, permutations
from collections import Counter, defaultdict
from functools import lru_cache
def C(a,k): return combinations(a,k)
T=list(C(range(7),3)); E=list(C(range(7),2))
ti={t:i for i,t in enumerate(T)}; ei={e:i for i,e in enumerate(E)}
P7=list(permutations(range(7))); P6=list(permutations(range(1,7)))
mp7=[tuple(ti[tuple(sorted(p[v] for v in t))] for t in T) for p in P7]
te=[sum(1<<ei[e] for e in C(t,2)) for t in T]
def mono(x): return sum(1<<i for i,m in enumerate(te) if x&m in (0,m))
def bits(x,n): return [i for i in range(n) if x>>i&1]
def orbit(x,maps,n):
    b=bits(x,n)
    return {sum(1<<p[i] for i in b) for p in maps}
reps=[48824,61112,111988,15796,40572,44280,44412,44536,48561,7804,7866,15797,42492,3964]
bank=set()
for x in reps: bank |= orbit(mono(x),mp7,35)
assert Counter(x.bit_count() for x in bank)=={4:2520,5:12215,6:4410,7:210}
groups={k:{s for s in bank if s.bit_count()==k} for k in (4,5,6,7)}
# every actual shadow contains a bank member
for s in {mono(x) for x in range(1<<20)}:
    b=[1<<i for i in bits(s,35)]
    assert any(any(sum(c) in m for c in C(b,k)) for k,m in groups.items())

R=list(C(range(1,7),2)); ri={e:i for i,e in enumerate(R)}
mp6=[tuple(ri[tuple(sorted(p[v-1] for v in e))] for e in R) for p in P6]
parts=[]
for s in bank:
    f=q=0
    for i in bits(s,35):
        t=T[i]
        if t[0]==0: f|=1<<ri[t[1:]]
        else: q|=1<<(i-15)
    parts.append((f,q))
@lru_cache(None)
def projected(a):
    Q=sorted({q for f,q in parts if f&a==f})
    small=[]
    for q in Q:
        if not any(g&q==g for g in small): small.append(q)
    return tuple(small)
rt=T[15:]
max_masks=[]; total_hist=[]; max_hist=[]
for k in range(4):
    links={sum(1<<i for i in b) for b in C(range(15),k)}
    total=0; maximal=0
    while links:
        a=next(iter(links)); links.difference_update(orbit(a,mp6,15))
        Q=projected(a)
        adj=[[q for q in Q if q>>i&1] for i in range(20)]
        deg=[sum((a>>i&1) and j in e for i,e in enumerate(R)) for j in range(1,7)]
        valid=set()
        def visit(i,s,c,d):
            if i==20:
                if c>=2 and all(d[j]+deg[j]>=k and k+c-d[j]-deg[j]>=2 for j in range(6)):
                    valid.add(s)
                return
            visit(i+1,s,c,d)
            x=s|1<<i
            if all(x&q!=q for q in adj[i]):
                new=d[:]
                for j in rt[i]: new[j-1]+=1
                visit(i+1,x,c+1,new)
        visit(0,0,0,[0]*6)
        total+=len(valid)
        for s in valid:
            if any((s|1<<i) in valid for i in range(20) if not(s>>i&1)): continue
            if any(not any(s&q==q for q in projected(a|1<<i))
                   for i in range(15) if not(a>>i&1)): continue
            maximal+=1; max_masks.append(a|(s<<15))
    total_hist.append(total); max_hist.append(maximal)
assert total_hist==[45139,13217,3317,299]
assert max_hist==[482,662,77,212]
left=set(max_masks); classes=[]
while left:
    a=next(iter(left)); O=orbit(a,mp7,35); left.difference_update(O)
    classes.append((min(O),len(O)))
assert len(classes)==46 and sum(n for a,n in classes)==87404
assert Counter(a.bit_count() for a,n in classes)=={6:1,7:5,8:12,9:16,10:7,11:5}
print(sorted(classes))
```

## Mathematical meaning

A seven-site colorability interface can now be represented by fourteen minimal monochromatic shadow types on the omission side, or by 47 minimal bad palette types on the allowed side. The two are monotone dual descriptions with different numbers, not arbitrary isomorphic objects. The named Fano omission is a literal entry, and the transition from six-site obstruction to seven-site genuine obstruction occurs exactly between allowed incidence eleven and twelve. For larger hosts or pinned boundaries, extra compatibility information is necessary; the dictionary is not a global proof of #151.
