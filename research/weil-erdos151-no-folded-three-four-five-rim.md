# No shortened nontrivial signed rim of arity 3, 4, or 5

2026-12-22. Resolves the qualification in [arity-prime separation](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/research/weil-erdos151-arity-prime-support-separation.md). For a K4-free simple graph, every surviving normalized signed light-tree clause with at most five distinct heavy variables has exactly its original number of boundary slots. In particular every arity-three clause is a single original literal triangle, with its three signs equal. This closes the cubic-vs-long denominator separation without an assumption on short folds.

## Proof
A light-tree component contains t distinct actual triangles. Construct an abstract triangulated polygon by gluing disjoint copies along the t-1 tree edges, attaching a new triangle along a boundary edge. Every vertex of this abstract disk is on its boundary, which has t+2 sides. Mapping the polygon to the original graph sends the boundary to a closed walk using exactly d distinct heavy edge names. Every vertex of every actual triangle is visited by this walk, because every abstract vertex is on the boundary. Its support H is a connected (simple) graph on <=d+1 vertices. If H has a cycle it has at most d vertices; if H is a tree every edge occurs at least twice in the closed walk, so t+2>=2d.

For at most 3,4,5,6 actual vertices the maximum number of triangles in a K4-free graph is respectively 1,2,4,8. For n=5 the unique extremal is K_{2,2,1}; for n=6 it is K_{2,2,2}. These finite facts can be checked with the complete independent enumeration below. The union of the t triangles is a K4-free subgraph on the same actual vertex set.

- d<=2: a tree would require t>=2d-2 but at most d+1 vertices. For d=2 there are at most one triangle, whose three heavy names are distinct; d=1 is impossible on two vertices. Cyclic H on <=2 vertices is impossible. Thus no surviving clauses below arity 3.
- d=3: a tree requires t>=4 but permits <=2 triangles; a cyclic H permits <=1. Hence t=1 and no fold.
- d=4: a tree requires t>=6 but permits <=4; cyclic H permits <=2. Since t+2>=d, t=2 and no fold.
- d=5: cyclic H permits t<=4. At t=3 there is no fold. At t=4 the union is K_{2,2,1} with all four triangles. Its triangle dual across shared edges is a 4-cycle. The light-tree uses three consecutive dual edges; the two triangles across the omitted shared edge are at odd distance in the tree. Their boundary occurrences have opposing literal signs (tree signs alternate). Hence the clause is tautological and deleted. In the tree case t>=8 and t<=8, so the union is K_{2,2,2} with all eight triangles. Its triangle dual is the cube, bipartite. Every omitted dual adjacency joins opposite tree shores, hence the corresponding repeated heavy edge has complementary signs. Again tautology.

The gluing argument is not a claim that the original triangle union is embedded as a disk: the abstract polygon map may identify vertices and sides. The crucial fact is that all named actual vertices are still read on its boundary. Distinct triangles map injectively as triangle labels because the light component used the actual triangles, not arbitrary duplicates.

## Complete finite checks
```python
from itertools import combinations
for n in range(3,7):
    edges=list(combinations(range(n),2))
    tris=list(combinations(range(n),3))
    fours=list(combinations(range(n),4))
    best=0; types={}
    for mask in range(1<<len(edges)):
        E={e for j,e in enumerate(edges) if (mask>>j)&1}
        if any(all(e in E for e in combinations(q,2)) for q in fours): continue
        t=sum(all(e in E for e in combinations(q,2)) for q in tris)
        if t>best: best=t; types={}
        if t==best:
            seq=tuple(sorted(sum(v in e for e in E) for v in range(n)))
            types[seq]=types.get(seq,0)+1
    print(n,best,types)
```
Results: n=3 best1 degree (2,2,2) count1; n=4 best2 (2,2,3,3) count6; n=5 best4 (3,3,3,3,4) count15; n=6 best8 (4,4,4,4,4,4) count15. The degree patterns uniquely determine the indicated complete multipartite graphs (complements consist of a matching with respectively one, two, three edges). Replayed independently using bitset adjacency.

## Consequence
The normalized Hall condition now gives the #151 selector whenever all longer arities are not divisible by 3, by Hardy's cubic literal-triangle elimination and the all-long Pfaffian escape. It also guarantees all surviving arity-four and arity-five clauses came from exactly two or three triangles respectively; no compressed sign geometry hides there. Arity six is the first possible target for nontrivial short folding, not an existence claim. The full #151 conjecture remains open.
