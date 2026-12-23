# Erdős 151: all max-incidence-eight triangle palettes are selectable

23 Dec 2026. Completes the two remaining dense-five-neighbor cases in [Euclid's max-eight frontier](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9) by simultaneous deletion of a codegree-four pair. This is an unconditional restricted selector theorem, NOT unrestricted Erdős 151.

**Theorem.** Every finite 3-uniform palette of allowed triangles with each vertex in at most eight triangles admits a red/blue coloring of its pairs with no allowed triangle monochromatic.

Suppose a minimal nonselector under deletion of allowed triangles exists. Every used pair has codegree at least two, and each vertex link fails universal extension (otherwise delete that vertex's incident triangles, color the remainder and extend). Euclid's cited theorem excludes all palettes without one of the dense links K5 minus two adjacent edges (type A) or K5 minus two disjoint edges (type B). Both have a neighbor of degree four representing a codegree-four pair uv. We eliminate each type.

## 1. Exact two-star extension test

Let W be the four third vertices of uv's pages. For u a dense link, its neighbors are precisely v and W. Delete v from the link of u. The residual graph A on W is K4 minus two edges of the same missing-edge type; for the two choices, use labels 0,1,2,3 and
    A0 = [(0,1),(0,2),(0,3),(1,2)] (paw: triangle plus one leaf),
    A1 = [(0,2),(0,3),(1,2),(1,3)] (square).
Delete u from the link of v, giving a residual graph B on W and e additional vertices. B has at most four edges; W vertices have degree at least one (pair codegree>=2), and every additional vertex has degree at least two. Thus e<=2, and the B graph has 2..4 edges.

Delete ALL triples incident to u or v, color the remaining palette by minimality. The boundary colors on A union B are fixed bits. A feasible u-star assignment alpha on W must avoid alpha_i=alpha_j=c_ij for any A edge. Likewise beta on W and the extra neighbors must obey B. The remaining bit on uv is free; its four pages can be satisfied exactly when alpha and beta do not agree at some W point on zero and another W point on one. Equivalently one of alpha & beta & 15, (~alpha)&(~beta)&15 is zero.

Exhausting the 250 allowed residual pairs (including all relative labels on W) gives ONLY the following failures:
- A0, B=A0, no extra vertices: two complementary boundary masks.
- A1, B a different square on W, no extra vertices: two complementary boundary masks for each of the two other squares. In either failure, the two edges in A intersection B have one color and the four exclusive edges the opposite color.
Every other relative residual pair extends for EVERY boundary assignment. See exact finite replay below. This is a two-vertex extension criterion, not a catalog of individual signed links.

## 2. Dense adjacent-missing type A0 is impossible

In a minimal nonselector, each degree-four partner v of type A0 vertex u must have B=A0 by the test. Label the common third vertices W={w,a,b,c} so the residual graph is edges wa,wb,wc,ab. Here w is u's OTHER codegree-four partner. The link of w already contains uv,ua,ub,uc,va,vb,vc: seven edges on five vertices. Its high neighbors u,v have fixed degree four, since u,v already use all eight pages. To be a failing link, the seven-edge graph needs one more edge, by the incidence-seven link catalog (it is not any of K/B/X/D). No new vertex is possible with one edge, by minimum link degree two. The extra edge must be one of ab,ac,bc. Apply the two-star test to u,w: it is again type A0 and the only failure requires the residual graph of w to match u's. Therefore the extra edge is ab.

All three high vertices u,v,w are now saturated: their pages consist of uvw, each pair of high vertices with each of a,b,c, and each individual high vertex with ab. In the link of c the component on u,v,w is an isolated triangle: each high vertex has codegree two with c, its two pages being with the other high vertices. Since c has incidence at most eight, the remainder of its link has at most five edges. Every such component is universally extensible by the <=7 local catalog, as is an isolated triangle. Hence c's whole link extends for every fixed coloring, contrary to minimality. This eliminates A0.

## 3. Dense disjoint-missing type A1 is impossible

Let u,v be its codegree-four pair. By the two-star test the residual graphs A,B must be different squares on W, with intersection a matching. Label W={a,b,c,d}, common matching ab,cd; choose the other matching of A to be ac,bd and of B to be ad,bc.

If either common matching edge has codegree exactly two, it is unconstrained in the palette remaining after deleting u,v (both its pages were deleted). Flip that boundary color if necessary to avoid the unique complementary failure masks of section 1. This gives an extension, contradiction. Thus ab and cd both have codegree>=3.

Consider the link of vertex a. It has five forced edges uv,ub,vb,uc,vd. The degrees of u,v in this link are exactly three, since both u and v exhaust their eight triangles and their cross pages are known. The neighbor b has degree>=3 by the previous paragraph, and c,d have degree>=2. At most three more edges are possible, all on b,c,d and at most one extra vertex z (each extra has degree>=2). Exhausting these residual links gives precisely four failing additions:
    {bc,bd};
    {bc,bd,cd};
    {bc,cz,dz};
    {bd,cz,dz}.
The exact replay is below; it uses all sign masks and vertex-bit assignments, not just the degree pattern.

Let alpha be the number of palette triangles abc,abd, and beta the number acd,bcd. If alpha=0 then neither a nor b could have an allowed failing addition, as each listed case contains bc or bd after relabeling. If alpha=1 then both a and b must be the third/fourth (extra-z) case, which forbids acd and bcd: beta=0. But the identical argument at c,d requires beta>=1. Thus alpha=2. Symmetrically beta=2.

Therefore all four triples on W are in the palette. All six vertices u,v,a,b,c,d now have incidence exactly eight (each W vertex has one uv page, two u-square pages, two v-square pages, and three W-only pages). They form an isolated palette component with exactly sixteen of the twenty possible triples on six vertices, missing only uad,ubc,vac,vbd.

This component has an explicit selector: label u=0,v=1,a=2,b=3,c=4,d=5 and color the following pairs RED:
    02,03,05,12,14,25,34.
Color every other pair BLUE. Directly all sixteen allowed triples contain both colors (there are exactly 72 such colorings by full enumeration, though this is not needed). No outside triangle touches these six vertices. Color the remainder by minimality and combine, contradiction.

Together with Euclid's exclusion of all other link palettes, this proves the theorem.

## 4. Exact finite replay
The following standalone Python uses only integers. In first census each A graph uses the four fixed labels; B has every possible labelled residual graph under the degree bounds. In second census the five mandatory link vertices are (u,v,b,c,d), with optional z.

```python
from itertools import combinations
def pairs(n): return list(combinations(range(n),2))
def degree(E,n):
    return [sum(i in e for e in E) for i in range(n)]
def assignments(E,colors,n):
    return [x for x in range(1<<n) if all(
        (x>>i&1)!=colors[(i,j)] or (x>>j&1)!=colors[(i,j)]
        for i,j in E)]
AA=[[(0,1),(0,2),(0,3),(1,2)],
    [(0,2),(0,3),(1,2),(1,3)]]
tested=0; bad=[]
for ai,A in enumerate(AA):
    for e in range(3):
        n=4+e
        for k in range(2,5):
            for B in combinations(pairs(n),k):
                if any(d<(1 if i<4 else 2) for i,d in enumerate(degree(B,n))): continue
                tested+=1
                E=sorted(set(A)|set(B)); failures=[]
                for c in range(1<<len(E)):
                    colors={ed:c>>i&1 for i,ed in enumerate(E)}
                    X=assignments(A,colors,4); Y=assignments(B,colors,n)
                    if not any(not(x&y&15) or not((~x)&(~y)&15) for x in X for y in Y):
                        failures.append(colors)
                if failures:
                    bad.append((ai,e,B,len(failures)))
                    assert e==0 and len(failures)==2
                    if ai==0: assert set(B)==set(A)
                    else:
                        assert degree(B,4)==[2]*4 and set(B)!=set(A)
                        C=set(A)&set(B)
                        assert len(C)==2
                        for col in failures:
                            b=col[next(iter(C))]
                            assert all(col[x]==b for x in C)
                            assert all(col[x]!=b for x in E if x not in C)
assert tested==250 and len(bad)==3

base=[(0,1),(0,2),(1,2),(0,3),(1,4)]
bad2=set()
for e in range(2):
    n=5+e
    opts=[(i,j) for i,j in pairs(n) if i>=2]
    for k in range(2,4):
        for A in combinations(opts,k):
            E=base+list(A); d=degree(E,n)
            if d[2]<3 or min(d)<2: continue
            if any(not assignments(E,{ed:c>>i&1 for i,ed in enumerate(E)},n)
                   for c in range(1<<len(E))):
                bad2.add((e,A))
assert bad2=={(0,((2,3),(2,4))),
              (0,((2,3),(2,4),(3,4))),
              (1,((2,3),(3,5),(4,5))),
              (1,((2,4),(3,5),(4,5)))}
missing={(0,2,5),(0,3,4),(1,2,4),(1,3,5)}
red={(0,2),(0,3),(0,5),(1,2),(1,4),(2,5),(3,4)}
assert all(0<sum(e in red for e in combinations(T,2))<3
           for T in combinations(range(6),3) if T not in missing)
```

## Archive transfer
- [Affine complement fixed-diagonal kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): delete two stars and retain the precise missing boundary assignments, rather than the coarse local rank.
- [64-tiling Sudoku weighted shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): the two distinct C4 squares on W share exactly a matching; their complementary obstruction masks retain the opposite-pair labels.
- [Catalan cycle port kernels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): the common matching edge can be freely flipped precisely if it has no outside page, a named phase release rather than a generic sign choice.

This closes the max-incidence-eight selector theorem conditional only on the already proved sparse-palette frontier and small link catalog; general incidence and unrestricted Erdős 151 remain open.
