# Every sixteen-face K6 block is removable at max incidence ten

23 Dec 2026. Completes the four-omission rung after [Euclid's seventeen-face gluing theorem](https://github.com/eliottcassidy2000/math/commit/aefebc56857e271ee0a537f04e020192a8f916cd). It handles actual arbitrary boundary colors; the inside selector may depend on those colors, unlike the prior stronger fixed-inside-selector criterion.

**Theorem.** In a minimal nonselector with maximum allowed-triangle vertex incidence ten, no six-site induced block can contain exactly sixteen allowed triangles. Thus any minimal max-ten nonselector other than K6 minus one face has at most FIFTEEN allowed triangles on each six-set (use the preceding 17/18-face results; >=19 already contains the known six-site obstruction). General max-ten-minus-K6 and unrestricted Erdős 151 remain open.

## 1. Exact boundary compression

Let S be the six-site block. Let O be its four omitted triples, r_i the number of omissions containing site i. Every inside site has at most r_i crossing triangles, since the total incidence cap is ten. In a minimal nonselector every used pair has codegree at least two. Thus an inside site with r_i<2 cannot have any crossing triangle. Call the remaining labeled sites active.

Classify crossing triangles as B (two inside sites, one outside mark) or C (one inside site, two outside). For each exterior mark q with any B triangle, the corresponding B graph G_q is a nonempty simple graph on the active inside sites. The mark is an actual exterior vertex, not a quotient. The unordered list of these graphs is a multiset, because two different exterior marks can carry identical B edges. Sum their degrees at i to obtain b_i<=r_i.

For an ordinary active site of residual 2, a single B occurrence at a mark can never occur. Its used cross pair requires another page; a second B at another mark would need its own second page; a C with that mark introduces another outer neighbor with only one page. Thus every B graph has degree either zero or two at residual-two sites. This exact prune limits the mark atlas.

After fixing the B graphs, at each inside site i build a simple C graph on its exterior neighbors. Its initially known vertices are precisely the incident B marks, with degree d>=1 from B. Its additional vertices are marks not incident to B at that site, possibly occurring at other sites. A C graph has at most r_i-b_i edges; a B mark of degree one requires at least one C edge, and every additional vertex must have C degree at least two. The other B marks need no C edge. There can be at most r_i-b_i additional vertices. This lists every possible C graph up to renaming the added vertices; **treat extra vertices as private per site and exterior C-edge colors as independent even when physical edges coincide**. This only enlarges the family of frozen signatures against which extension is tested, so a universal positive result implies the physical one. B labels remain shared exactly across inside sites. If b_i=0, the C-only component has <=4 edges and min degree2, hence is universally extensible (a triangle or quadrilateral, or empty), independently of all cross variables elsewhere. We may omit that component from the atlas.

## 2. Extension test uses only active-edge pins

For a fixed four-omission shape, enumerate all valid inside selectors (2^15 possible red-edge masks), and store their projections onto pairs of active sites. This is valid: every outside triangle involving two inside sites only uses their active pair. For any candidate assignment to the free cross-pair bits, every B triangle whose two spokes agree forces one internal active edge to be the opposite color. If these pins contradict each other, reject; otherwise accept the B part precisely when the projected inside selector bank has a completion. C triangles with equal-colored spokes likewise force an exterior edge to the opposite color; mark all frozen C-edge colorings consistent with these pins. If the spokes differ, the triangle imposes no pin. Union over all cross-bit assignments. Each chart must cover every frozen color word.

This proof respects any arbitrary coloring of the outside palette chosen by minimality, since the sole exterior requirements are exactly the C-edge colors; use the corresponding frozen word when selecting an inside/boundary extension.

## 3. Exact finite result

There are twenty-one unlabeled shapes of four omitted triples on six sites, obtained by S6 orbit enumeration of the 4845 omissions. Run the mark multiset and independent C chart algorithm for every shape:
    988 viable B-mark patterns
    999 B/C charts
    2075 frozen signatures
    maximum eight free cross-pair bits
    ZERO failures.

For independent reproducibility the table below gives canonical omission mask (lex order on the 20 triples), active residual profile, viable B patterns, C charts, frozen signs, respectively.

```
15      4,4         3    6   101
23      4,3,2,2    16   22    89
71      4,3,2       4    6    26
65543   3,3,2,2,2 75   75   156
131079  3,3,2,2    15   15    33
531     4,2,2,2     8    8     8
1043    3,3,3,3    88   88   623
2067    3,3,3,2    33   33   115
32787   3,3,2,2    15   15    33
163     4,2,2,2,2 44   44    44
291     4,2,2,2     8    8     8
4131    3,3,3       9    9    34
8227    3,3,2,2,2 75   75   156
16419   3,3,2,2    15   15    33
32803   3,3,2,2    15   15    33
524323  3,2,2,2,2 38   38    38
33283   3,3,2,2    15   15    33
66051   3,2,2,2,2 38   38    38
262659  3,2,2,2,2 38   38    38
786435  2,2,2,2,2,2 218 218 218
278657  2,2,2,2,2,2 218 218 218
```

The two cases with both residual4 and residual3 are explicitly covered (masks 23,71), as is the four-residual single mark with four active neighbors (163). The interior selector is not frozen: the K4 marked branch can be repaired by choosing a different inside coloring.

## 4. Standalone replay

For brevity the orbit-representative masks above can be verified by the short S6 coverage test below. The remaining algorithm follows the exact hosted bit-mask computation that gave the counts.

```python
from itertools import combinations, product, permutations
from functools import lru_cache
def C(a,k): return list(combinations(a,k))
V=list(range(6)); T=C(V,3); E=C(V,2)
ti={t:i for i,t in enumerate(T)}; ei={e:i for i,e in enumerate(E)}
reps=[15,23,71,65543,131079,531,1043,2067,32787,163,291,4131,8227,16419,32803,524323,33283,66051,262659,786435,278657]
allO=set()
for a in reps:
    O=[t for i,t in enumerate(T) if a>>i&1]
    orbit={sum(1<<ti[tuple(sorted(p[i] for i in t))] for t in O) for p in permutations(V)}
    assert not (allO&orbit); allO|=orbit
assert len(allO)==4845

def solve(a):
    O=[t for i,t in enumerate(T) if a>>i&1]
    r=[sum(i in t for t in O) for i in V]
    active=[i for i in V if r[i]>=2]; R=[r[i] for i in active]; n=len(R)
    e=C(range(n),2)
    it=[[ei[x] for x in C(t,2)] for t in T if t not in O]
    proj=[ei[(active[i],active[j])] for i,j in e]
    selectors={sum((x>>j&1)<<i for i,j in enumerate(proj))
               for x in range(1<<15)
               if all(not((x>>i&1)==(x>>j&1)==(x>>k&1)) for i,j,k in it)}
    @lru_cache(None)
    def ok(pin,one): return any(x&pin==one for x in selectors)
    mark=[]
    for g in range(1,1<<len(e)):
        es=[x for i,x in enumerate(e) if g>>i&1]
        d=[sum(i in x for x in es) for i in range(n)]
        if all(v<=R[i] and not(v==1 and R[i]==2) for i,v in enumerate(d)):
            mark.append((es,d))
    def c_options(inc,ri):
        b=sum(d for j,d in inc); lim=ri-b
        if not b: return [[]] # independent C-only universally extendable
        known=[j for j,d in inc]; odd=[j for j,d in inc if d==1]
        out=[]
        for z in range(lim+1):
            extra=list(range(-1,-z-1,-1)); L=known+extra
            for k in range(lim+1):
                for es in C(C(L,2),k):
                    if any(sum(i in x for x in es)<1 for i in odd): continue
                    if any(sum(i in x for x in es)<2 for i in extra): continue
                    out.append(es)
        return out
    stat=[0,0,0,0]
    def process(ms):
        inc=[[(j,d[i]) for j,(es,d) in enumerate(ms) if d[i]] for i in range(n)]
        op=[c_options(inc[i],R[i]) for i in range(n)]
        if any(not x for x in op): return
        stat[0]+=1
        for cs in product(*op):
            idx={}
            def key(i,j):
                if (i,j) not in idx: idx[i,j]=len(idx)
                return idx[i,j]
            B=[(key(u,j),key(v,j),e.index((u,v)))
               for j,(es,d) in enumerate(ms) for u,v in es]
            cc=[(key(u,j),key(u,k)) for u,es in enumerate(cs) for j,k in es]
            num=1<<len(cc)
            hit=set()
            for x in range(1<<len(idx)):
                pin=one=0; valid=True
                for u,v,j in B:
                    p,q=x>>u&1,x>>v&1
                    if p!=q: continue
                    k=1<<j; c=1-p
                    if pin&k and (one>>j&1)!=c:
                        valid=False; break
                    pin|=k
                    if c: one|=k
                if not valid or not ok(pin,one): continue
                f=o=0
                for j,(u,v) in enumerate(cc):
                    p,q=x>>u&1,x>>v&1
                    if p==q:
                        f|=1<<j
                        if not p: o|=1<<j
                hit.update(y for y in range(num) if y&f==o)
                if len(hit)==num: break
            assert len(hit)==num
            stat[1]+=1; stat[2]+=num; stat[3]=max(stat[3],len(idx))
    def dfs(start,ms,d):
        process(ms)
        for j in range(start,len(mark)):
            g=mark[j]; dd=[x+y for x,y in zip(d,g[1])]
            if all(x<=y for x,y in zip(dd,R)): dfs(j,ms+[g],dd)
    dfs(0,[],[0]*n)
    return stat
s=[solve(a) for a in reps]
assert [sum(x[i] for x in s) for i in range(3)]==[988,999,2075]
assert max(x[3] for x in s)==8
```

All physical boundary aliasings are specializations of these independent-sign charts, so the result is valid even in an arbitrarily large ambient palette. Delete all triangles touching S, select the remainder by minimality, then use the tested extension and inside selector. Contradiction. The next omission-count rung is five.
