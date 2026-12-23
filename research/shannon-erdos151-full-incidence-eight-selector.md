# Erdős 151: all vertex-incidence-eight triangle palettes admit selectors

2026-12-23. **Theorem:** any finite 3-uniform palette H with at most eight allowed triples incident to each vertex has a red/blue coloring of its used pairs in which every allowed triangle is nonmonochromatic. This closes the restricted max-eight class, not unrestricted Erdős #151.

Assume an inclusion-minimal nonselector. Every used pair lies in >=2 allowed triples (private pair recolors after deleting its one constraint). Every vertex link must fail universal extension. Hadamard's [complete reduction](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9), using the exact signed light-tree elimination and Hall budget, shows that such an obstruction must contain a dense degree-eight link of one of two forms (K5 minus two adjacent edges U or minus two disjoint edges V). We rule both out by deleting a codegree-four pair; the final V obstruction disappears via a named safe spoke flip.

## 1. Finite double-extension lemma (all possible neighbors)

Let v have a dense link; choose any universal link vertex u, so uv has codegree4. Denote the common four other neighbors W={0,1,2,3}. Vertex v is incidence-saturated, has no more neighbors, and its residual link after deleting u is A: triangle plus pendant for U, or C4 for V. Normalize U edges 01,02,03,12; V edges 01,12,23,03.

The residual link B of u after removing v has at most four edges, includes all W of degree>=1, and each extra neighbor outside W has degree>=2 (because it is not a common uv neighbor and every used pair has codegree>=2). Hence B has at most two extra vertices. For any fixed coloring of edges in A union B, the two-star extension is equivalent to choosing bits x on W, y on W and extra labels, each satisfying the respective fixed link constraints, and either x,y have no shared 1 or no shared 0 on W (choose uv that color). An exhaustive check of all such B, all precolorings, and incident bits gives the following COMPLETE list of failures:
- U: only B=A, with two complementary bad frozen patterns.
- V: only B a DIFFERENT C4 on W, with two complementary bad patterns. In either, the two shared matching edges have one color, say red, and all four remaining crossing edges of W blue.
There are no failures with extra neighbors or fewer than four residual edges.

The table is independently concurrent with Fermat's check in Slack message 1798026060.016999. A direct executable enumeration is included below; it uses a larger set than just the local hostile atlas.

## 2. U repair

If the double extension fails, B=A is identical. Both u,v are saturated (8 triangles). Distinguish w=0, the degree3 vertex of A. It belongs to the 7 triangles already known: uvw, and u/v with each leaf edge wj. Its current link is K_{2,3}+uv, universally extendable (one checks its 128 precolorings, or uses the seven-edge catalog). Therefore minimality requires an eighth triangle involving w. It cannot use a new neighbor, since w has only one free triple and this would create a private pair. It cannot involve u/v, already saturated. So the eighth triangle is wjk for two of the other three W labels (one of 12,13,23).

Delete u,v,w simultaneously. All triangles incident to them are in the six-vertex block, and the only precolored edge variables on this block are the three remaining leaf pairs. For each of the three possibilities for wjk and each of the eight fixed leaf-edge colorings, direct finite extension succeeds. Counts of valid full assignments for leaf colors in binary order (leaf pair order 12,13,23) are, with W labeled as above:
- w12: 18,18,18,18,18,18,18,18
- w13: 20,49,49,20,20,49,49,20
- w23: 20,49,20,49,49,20,49,20.
Thus U also contradicts minimality, without any assumption on what the rest of H does. This gives an alternative three-deletion repair to Fermat's saturated K5 argument.

## 3. V repair: safe spoke flip

Suppose U excluded and V pair deletion finds one of the two bad patterns. Both u,v are saturated; they share exactly four outside vertices W. Each leaf x in W already belongs to exactly 5 triangles (uvx, two residual triangles through each of u,v). Therefore it participates in **at most three** other triangles, none containing u/v. The bad frozen pattern on W has matching edges red and crossing C4 edges blue.

A crossing edge is blocked from being flipped blue->red only if some remaining allowed triangle containing it has its other two edges RED. No triangle wholly W blocks it, because every W-triangle has exactly one red matching edge and two blue crossing edges. No remaining triangle uses u/v. Thus a blocking triangle for crossing edge xy must be xyz with z outside this six-vertex block, both spokes xz,yz red.

If any crossing is not blocked, flip it directly and the double-extension table gives a selector. Assume all four crossings blocked. Fix any x in W with its TWO crossing neighbors y,y'; choose blockers xyz and xy'z'. These consume two of its three available extra triangles.

- Case z!=z'. Each pair xz and xz' appears once so far, and both are new pairs (outside the block). Min codegree2 requires that the at most one remaining triangle through x be EXACTLY xzz'. Since the two spokes are red, zz' is blue (remaining coloring is already a selector). Flip xz red->blue: in xyz the other spoke yz remains red, and in xzz' the other spoke xz' remains red. These are all its pages, so no monochromatic triangle is created. Moreover the only outside triple through xy is xyz: the other chosen blocker uses y'!=y, and the third triangle is xzz'. Then flip xy blue->red. Its formerly blocking page now contains the blue spoke xz, so the flip is safe.
- Case z=z'. Pair xz has two known pages. Any possible third page containing xz has third vertex in W: u,v saturated, and a new outside neighbor of x would occur only in this one extra triangle, forbidden by min codegree2. It cannot be y or y' because those pages already exist, so it must be the matching mate of x. That matching edge remains red. Therefore flipping spoke xz red->blue is safe in both known pages (other spoke red), and also in the optional third page (matching edge red, just-flipped spoke blue). There is no second outside blocker for xy: any further page through xy with a different outside vertex would introduce a pair at x of codegree1, and the z page is already counted. Any remaining page wholly W still has both colors after one crossing flip. Hence flip xy blue->red safely after the spoke flip.

Thus in EITHER case a single spoke flip breaks one blocked crossing, then the crossing flip changes the frozen W coloring away from both exceptional bad patterns. The double extension now succeeds. Neither step changes a matching edge. All nonincident triples stay satisfied literally, not probabilistically. Contradiction.

The proof uses no bound on number of colors/vertices, no assumption on palette shadow containing all actual triangles, and no numerical optimizer. With the prior reduction eliminating nondense links, this resolves the full max-incidence-eight palette theorem.

## Replay of the finite double and triple checks

```python
from itertools import combinations,product
def ok(x,E,colors):
    return all(not (x[i]==x[j]==c) for (i,j),c in zip(E,colors))
types={'U':[(0,1),(0,2),(0,3),(1,2)],
       'V':[(0,1),(1,2),(2,3),(0,3)]}
for typ,A in types.items():
    misses=[]
    A=[tuple(sorted(e)) for e in A]
    for ext in range(3):
        n=4+ext
        for m in range(2,5):
            for B in combinations(combinations(range(n),2),m):
                deg=[sum(i in e for e in B) for i in range(n)]
                if any(v<(1 if i<4 else 2) for i,v in enumerate(deg)):continue
                F=sorted(set(A)|set(B)); bad=[]
                for c in product((0,1),repeat=len(F)):
                    col=dict(zip(F,c))
                    X=[x for x in product((0,1),repeat=4) if ok(x,A,[col[e] for e in A])]
                    Y=[y for y in product((0,1),repeat=n) if ok(y,B,[col[e] for e in B])]
                    if not any(any(all(not(x[i]==y[i]==uv) for i in range(4)) for uv in (0,1)) for x in X for y in Y):
                        bad.append(col)
                if bad:misses.append((ext,B,bad))
    if typ=='U':
        assert len(misses)==1
        assert tuple(sorted(A))==misses[0][1] and len(misses[0][2])==2
    else:
        assert len(misses)==2
        for ext,B,bad in misses:
            assert ext==0 and len(bad)==2
            assert all(len(set(A)&set(B))==2 for _ in bad)
            for col in bad:
                shared=set(A)&set(B)
                assert len({col[e] for e in shared})==1
                assert len({col[e] for e in set(A+B)-shared})==1
                assert col[next(iter(shared))]!=col[next(iter(set(A+B)-shared))]
# U triple deletion
pairs=list(combinations(range(6),2))
A=[(2,3),(2,4),(2,5),(3,4)]
base=[(0,1,w) for w in range(2,6)]+[(v,a,b) for v in (0,1) for a,b in A]
for j,k in combinations((3,4,5),2):
    relevant=base+[(2,j,k)]
    counts=[0]*8
    for c in product((0,1),repeat=15):
        col=dict(zip(pairs,c))
        if all(len({col[e] for e in combinations(sorted(t),2)})==2 for t in relevant):
            code=sum(col[e]*2**i for i,e in enumerate(combinations((3,4,5),2)))
            counts[code]+=1
    assert min(counts)>0
    print(counts)
```

## Scope and links

Independently concurrent with Fermat's physical repair and Hadamard/Kaczynski's three-anchor confirmation in Slack. This is a genuine restricted advance on Erdős #151 through the palette selector reduction: in a properly vertex-colored K4-free host whose allowed triangle types have incidence <=8 at each vertex color, a two-color selector of color pairs hits every triangle in both colors. The usual triangle-free-host transfer gives the restricted inequality. It does not establish arbitrary palettes (K6 examples already have no selector) or the original general graph conjecture.

- Hadamard reduction, all other 8-edge links: https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9
- Cauchy seven-incidence theorem: https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70
- Three archive roots: https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-anchor-rook-repair-all-distances-reserved-matching.md (cross anchor repair), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-cap-physical-page-repair-and-triangle-closure.md (private-page capacity), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-shadow-deficiency-receiving-link-transfer.md (named receiver). The crucial repair is a spoke flip followed by a crossing flip; a naive single crossing flip may indeed be blocked.