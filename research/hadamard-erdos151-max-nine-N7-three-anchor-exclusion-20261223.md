# Max-nine Erdős 151: overloaded link N7 is eliminated

23 Dec 2026. Continuing [Euclid's catalog and unified tariff](https://github.com/eliottcassidy2000/math/commit/2928f2920ce43b9c94873f62b6f6f7c4ea1b0f7f) and the [three five-page exclusions](https://github.com/eliottcassidy2000/math/commit/fb791f482394095727d10ef3401de571acf2b8a7). N7 means index 7 of the cited nine-edge catalog, with edges 01,03,04,05,12,13,15,23,24. It cannot appear in an inclusion-minimal max-incidence-nine nonselector.

## Two-anchor screening

At a vertex u with N7 link, choose its neighbor corresponding to 1 as v (codegree four). Their four common third vertices are 0,2,3,5 in the catalog, rename them W=0,1,2,3, and rename u's remaining neighbor (catalog 4) to 4. Write u=5,v=6 in the physical chart. The residual link after deleting v from u is exactly
    A={02,04,03,12,14}.
The residual link of v after deleting u contains W, each of its four vertices has degree at least one, and any additional vertex degree at least two. There are at most five residual edges, hence at most three additional vertices. If there is an outsider, any one of them may be the named extra label 4 of u, or all may be different; relabeling outsiders allows the first to represent an overlap.

Exactly as in the max-eight two-star test, for any colors of edges A union B, form bitmasks of possible restrictions of feasible u-star and v-star assignments to W. A pair of restrictions x,y can extend across uv iff one of (x&y&15), (~x&~y&15) is zero. Exhausting all 1,456 labeled residual placements (748 without overlap, 708 with one possible overlap after renaming) gives only FOUR hostile charts, each with no outsider and residual graph B a K4 minus one edge:
    B0={01,02,03,12,23}
    B1={01,02,03,13,23}
    B2={01,02,12,13,23}
    B3={01,03,12,13,23}.
They have respectively 8,18,16,8 bad frozen boundary masks. In particular both u and v are then saturated at incidence nine.

## Upgrade to three anchors

In all four hostile placements delete also common neighbor w=0. The known link of w contains seven, seven, six, six edges respectively. Since u,v are already saturated, its remaining <=2,2,3,3 edges involve only other physical labels 1,2,3,4 and possible new outsiders. Every previously absent neighbor in the whole completed link must have degree >=2, including any old physical site not already adjacent to w. Thus at most rem new labels outside the chart need be considered. Enumerate all such edge sets, discard unused outsider names and final degrees below two. There are 11,11,36,36 completions in the four placements. For each, delete ALL triangles touching u,v,w, and check every frozen exterior-edge assignment using a single shared set of free anchor incident pair bits. There are 200,320,1904,1904 boundary signatures, respectively. ALL 4,328 signatures extend, across 94 charts; at most 15 free bits. No extra compatibility condition on the ambient host is used.

This contradicts minimality whether the two-anchor extension succeeds directly or requires the third anchor. Thus N7 is fully excluded at max-nine, not merely when its partner is of a special type. Together with the earlier three codegree-five exclusions this reduces the nine-edge exceptions by another type. The unrestricted max-nine and Erdős 151 problems remain open.

## Exact algorithm (standalone Python)

```python
from itertools import combinations
def C(a,k): return list(combinations(a,k))
A=[(0,2),(0,4),(0,3),(1,2),(1,4)]
def feasible(E,n):
    out=[]
    for c in range(1<<len(E)):
        f=0
        for x in range(1<<n):
            if all((x>>i&1)!=(c>>k&1) or (x>>j&1)!=(c>>k&1)
                   for k,(i,j) in enumerate(E)):
                f |= 1<<(x&15)
        out.append(f)
    return out
F=feasible(A,5)
comp=[sum(1<<y for y in range(16)
          if not(x&y&15) or not((~x)&(~y)&15)) for x in range(16)]
def allowed(f):
    v=0
    for x in range(16):
        if f>>x&1: v |= comp[x]
    return v
F=list(map(allowed,F))
hostile={}; tested=0
for e in range(4):
    n=4+e
    for k in range(2,6):
        for B in C(C(range(n),2),k):
            if any(sum(i in t for t in B)<(1 if i<4 else 2) for i in range(n)): continue
            G=feasible(B,n)
            for overlap in (False,True):
                if overlap and not e: continue
                BB=[tuple(i if i<4 or overlap else i+1 for i in t) for t in B]
                U=sorted(set(A)|set(BB))
                ia=[U.index(t) for t in A]; ib=[U.index(t) for t in BB]
                def proj(c,I): return sum((c>>j&1)<<i for i,j in enumerate(I))
                fail=sum(not(F[proj(c,ia)] & G[proj(c,ib)])
                         for c in range(1<<len(U)))
                tested+=1
                if fail:
                    assert not e
                    hostile[B]=fail
assert tested==1456
Bs=[((0,1),(0,2),(0,3),(1,2),(2,3)),
    ((0,1),(0,2),(0,3),(1,3),(2,3)),
    ((0,1),(0,2),(1,2),(1,3),(2,3)),
    ((0,1),(0,3),(1,2),(1,3),(2,3))]
assert hostile==dict(zip(Bs,[8,18,16,8]))

def extend(T,H):
    E=sorted({e for t in T for e in C(t,2)})
    X=[e for e in E if set(e)&H]; R=[e for e in E if not(set(e)&H)]
    ix={e:i for i,e in enumerate(X)}; ir={e:i for i,e in enumerate(R)}
    I=[]; J=[]
    for t in T:
        es=C(t,2); p=[ix[e] for e in es if e in ix]
        if len(p)==3: I.append(p)
        else: J.append(p+[ir[next(e for e in es if e in ir)]])
    hit=set()
    for x in range(1<<len(X)):
        if any((x>>a&1)==(x>>b&1)==(x>>c&1) for a,b,c in I): continue
        force=one=0; ok=True
        for a,b,c in J:
            u,v=x>>a&1,x>>b&1
            if u!=v: continue
            bit=1<<c; need=1-u
            if force&bit and ((one>>c&1)!=need):
                ok=False; break
            force|=bit
            if need: one|=bit
        if ok: hit.update(y for y in range(1<<len(R)) if y&force==one)
        if len(hit)==1<<len(R): break
    assert len(hit)==1<<len(R)
    return 1<<len(R),len(X)

stats=[]
for B in Bs:
    base=[(i,5,6) for i in range(4)]+[e+(5,) for e in A]+[e+(6,) for e in B]
    w=0
    lt=[tuple(i for i in t if i!=w) for t in base if w in t]
    rem=9-len(lt)
    cases=masks=0; maxfree=0
    for ne in range(rem+1):
        V=list(range(1,5))+list(range(7,7+ne))
        for k in range(rem+1):
            for R in C(C(V,2),k):
                E=lt+list(R)
                actual={i for t in E for i in t}
                if any(sum(i in t for t in E)<2 for i in actual): continue
                if any(i not in actual for i in range(7,7+ne)): continue
                T=base+[tuple(sorted(t+(0,))) for t in R]
                m,f=extend(T,{0,5,6})
                cases+=1; masks+=m; maxfree=max(maxfree,f)
    stats.append((cases,masks,maxfree))
assert stats==[(11,200,15),(11,320,15),(36,1904,15),(36,1904,15)]
```

The split into two-anchor screening and third-anchor extension is crucial: a 1,456-placement search becomes just four named hostile charts, not an enumeration of all three-star configurations. This is the same shared-register mechanism as the max-eight proof and four-anchor identical-dense exclusion; it proves a specific new case without presuming all overloaded types behave identically.
