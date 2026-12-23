# Max-nine frontier: twins of K5-minus-one links are universally removable

23 Dec 2026. First extension of the [max-eight two-star repair](https://github.com/eliottcassidy2000/math/commit/16b5461aee259986351a643013641a4c59b986fb) and [Euclid's independent max-eight closure](https://github.com/eliottcassidy2000/math/commit/26cfeec604a2e4e2f8bd8b54d0dc93925c12a5fb).

**Theorem (a genuine max-nine exclusion).** In an inclusion-minimal nonselector palette of maximum vertex incidence nine, there cannot be a codegree-four pair uv such that both links are K5 minus one edge and their residual graphs after deleting the partner are identical. The proof does not require private boundary edges, nor that other vertices have dense links.

## Four-anchor closure

Let common neighbors W={w,z,a,b}, with the identical residual graphs missing ab, so w,z are u and v's additional codegree-four neighbors. Delete the four anchors u,v,w,z, not just u,v. Their mandatory local triangles are all four triples of the four anchors, and each of a,b with all five anchor pairs except wz. There are fourteen mandatory triangles.

u,v have exhausted their nine pages and no further triangle touches either. Each of w,z has used seven pages, with only two spare. In the link of w, remove the already saturated neighbors u,v; the possible extra edges are among {z,a,b} and extra vertices. Every extra vertex must have link degree at least two by minimality. With <=2 available edges, there is at most one new vertex c. If none, take any subset of <=2 edges of the triangle on z,a,b. If c exists, exactly two edges join it to two distinct vertices of that triangle. These are ten local options. The same holds at z. The two choices must agree on every triangle containing both w,z. If both have a new vertex, the two can be equal or different; both cases were checked. Thus the entire four-anchor incident palette is in a finite list of 25 labeled charts (up to the redundant duplicate lists of unused names).

Every one admits extension for EVERY exterior pair coloring. The exact replay below enumerates at most sixteen unknown bits, and 90 total frozen masks across all charts. There are ZERO failed signatures. Hence delete all triangles touching the anchors, color the rest by minimality, extend, contradiction. This is a larger live-anchor repair without any reliance on a particular chosen rest coloring.

In the fully saturated case where both wz+a and wz+b are the added triangles, the repair is transparent: color the anchor K4 as a red path and its blue complement; extend each of a,b independently to the red/blue complementary 5-cycles. No triangle with both a and b contains an anchor, so their mutual color is irrelevant. The finite list closes the additional external-page cases, too.

## Exact replay (Python)

```python
from itertools import combinations
def C(a,k): return list(combinations(a,k))
base=C(range(4),3)+[ij+(a,) for ij in C(range(4),2)
                   if ij!=(2,3) for a in (4,5)]
def options(h,other,new):
    v=[other,4,5]
    E=C(v,2)
    r=[list(es) for k in range(3) for es in C(E,k)]
    r += [[(x,new),(y,new)] for x,y in C(v,2)]
    return [frozenset(tuple(sorted((h,)+e)) for e in es) for es in r]
seen=set(); cases=0; masks=0; max_v=0
for shared in (True,False):
    for A in options(2,3,6):
        for B in options(3,2,6 if shared else 7):
            if any(3 in t and t not in B for t in A): continue
            if any(2 in t and t not in A for t in B): continue
            T=frozenset(base)|A|B
            if T in seen: continue
            seen.add(T)
            E=sorted({e for t in T for e in C(t,2)})
            X=[e for e in E if e[0]<4]
            R=[e for e in E if e[0]>=4]
            ix={e:i for i,e in enumerate(X)}
            ir={e:i for i,e in enumerate(R)}
            I=[]; J=[]
            for t in T:
                es=C(t,2)
                p=[ix[e] for e in es if e in ix]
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
                if ok:
                    hit.update(y for y in range(1<<len(R)) if (y&force)==one)
                if len(hit)==1<<len(R): break
            assert len(hit)==1<<len(R)
            cases+=1; masks+=1<<len(R); max_v=max(max_v,len(X))
assert (cases,masks,max_v)==(25,90,16)
```

This is a pair-to-four-anchor transfer: the missing edge of K5 dictates the degree budget of the two extra high anchors, and min-codegree dictates how each may connect to unknown exterior vertices. The general max-nine selector remains open.
