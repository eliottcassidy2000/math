# Erdős 151: every max-nine palette on at most seven vertices is selectable

23 Dec 2026. Extends [Euler's exact six-vertex criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1798026333069409) with a sharply scoped seven-vertex covering theorem. This does not close max-nine for unbounded vertices.

**Theorem.** On at most seven vertices, a triangle palette with maximum incidence nine admits a selector. The degree threshold nine is sharp within seven vertices (take K6 minus one allowed triangle, plus an isolate, which has a nonselector and maximum incidence ten). In fact every such seven-vertex palette admits a coloring of the whole K7 with exactly FOUR monochromatic triangles, all among the omissions.

## 1. Three witnesses for four-triangle shadows
On vertices 0,...,6, color a listed edge red and all other edges blue. The following are three distinct shadows of four monochromatic triangles, described by explicit edge masks in lex order on the 21 unordered edges:
    mask 48824 gives {012,234,356,456};
    mask 61112 gives {012,124,356,456};
    mask 111988 gives {035,124,236,456}.
Their relabeling orbits have respectively 630,630,1260 elements and are disjoint. All contain seven labels; shades are not needed. Thus it suffices to prove that any omitted triple family of min vertex degree six contains one of these 2520 four-triangle shadows.

Why degree six? K7 has 15 triples at every vertex, so degree at most nine in the palette is exactly degree at least six in its complement. We are seeking an embedded shadow of a valid two-edge-coloring, not merely any triangle hypergraph of size four.

## 2. Reduce complement search to 21 six-edge links

Suppose an omitted family F has min degree>=6 and avoids all three shadow orbits. Removing triples preserves avoidance. Delete triples while all degrees stay >=6; in the resulting family some vertex has degree exactly six (if all >=7, any present triple could be removed). Relabel that vertex 0. Its incident omitted triples form a graph of six edges on the other six labels. There are only 21 unlabeled six-edge graphs on six vertices (including isolates); exact representatives are obtained by the 720 S6 permutations, reducing all 5005 subsets.

For any one of these 21 links L, every four-shadow uses 0 exactly once or twice (all use every vertex, with degrees 1 or 2). If the shadow's 0-link is contained in L, prohibit its remaining 2- or 3-edge triple subset on the six other vertices. Otherwise that shadow cannot occur in this link chart. Thus each chart is a 20-variable Boolean forbidden-subset problem with clauses of length two or three. Enumerate all downward-closed shadow-free sets in each chart. Each vertex j!=0 must still receive at least 6-deg_L(j) omitted triples. Across the 21 links the 25,175 feasible shadow-free tail sets have ZERO satisfying this six-coordinate lower bound. Some have ten triples in the tail (so mere total size cannot prove it); the named degree vector is the decisive extra information.

This proves the theorem. Sharpness: a six-vertex palette omitting only one triple has no selector by Euler's mixed-corner bound. A seventh isolate does not change this. Smaller palettes can be padded with isolates and the seven-vertex theorem applies.

## 3. Standalone integer replay (no 2^21 coloring search required)

```python
from itertools import combinations,permutations
def C(a,k): return list(combinations(a,k))
E=C(range(7),2); T=C(range(7),3)
ei={e:i for i,e in enumerate(E)}; ti={t:i for i,t in enumerate(T)}
R=C(range(1,7),2); ri={e:i for i,e in enumerate(R)}
p6=list(permutations(range(1,7))); p7=list(permutations(range(7)))
shadows=set()
for mask,want in [(48824,630),(61112,630),(111988,1260)]:
    M=[t for t in T if len({mask>>ei[e]&1 for e in C(t,2)})==1]
    assert len(M)==4
    orbit={sum(1<<ti[tuple(sorted(p[i] for i in t))] for t in M)
           for p in p7}
    assert len(orbit)==want and not (orbit&shadows)
    shadows |= orbit
assert len(shadows)==2520
left=set(sum(1<<i for i in s) for s in C(range(15),6))
reps=[]
while left:
    a=next(iter(left)); reps.append(a)
    es=[e for i,e in enumerate(R) if a>>i&1]
    left.difference_update(sum(1<<ri[tuple(sorted(p[i-1] for i in e))] for e in es)
                           for p in p6)
assert len(reps)==21
parts=[]
for s in shadows:
    f=0; q=0
    for i,t in enumerate(T):
        if s>>i&1:
            if t[0]==0: f|=1<<ri[t[1:]]
            else: q|=1<<(i-15)
    parts.append((f,q))
rt=T[15:]; assert len(rt)==20
total=0; maximum=0
for a in reps:
    forbid=sorted(set(q for f,q in parts if f&a==f))
    small=[]
    for q in forbid:
        if not any(g&q==g for g in small): small.append(q)
    adj=[[q for q in small if q>>i&1] for i in range(20)]
    need=[6-sum((a>>i&1) and j in e for i,e in enumerate(R))
          for j in range(1,7)]
    def visit(i,s,d):
        global total,maximum
        if i==20:
            total+=1; maximum=max(maximum,s.bit_count())
            assert not all(x>=y for x,y in zip(d,need))
            return
        visit(i+1,s,d)
        x=s|1<<i
        if all(x&q!=q for q in adj[i]):
            new=d[:]
            for j in rt[i]: new[j-1]+=1
            visit(i+1,x,new)
    visit(0,0,[0]*6)
assert (total,maximum)==(25175,10)
```

The finite replay was run independently in hosted integer-mask code, first finding the four-mono shadows among all 2^21 graph colorings (11340 colorings have exactly four monochromatic triangles), then checking the 21 complement charts. The witness-only script avoids the large first search.

## Three archive bridges
- [64 tiling's weighted opposite pair shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): avoid a particular named orbit pattern, not just four arbitrary omitted cells.
- [Controlled fourth moment versus odd count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): a coarse total is insufficient; at most ten tail triples still leaves enough capacity in aggregate, but the six named incidence requirements block every case.
- [Joint action kernel receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md): the six-edge fixed link is a complete register from which the forbidden tail patterns are computed exactly.

The obstruction search now requires at least eight vertices for max-nine minimal nonselectors. It does not settle the general palette conjecture or unrestricted Erdős 151.
