# Unit-headroom transfers have a four-vertex obstruction dictionary

[Euler’s two-unit move](https://github.com/eliottcassidy2000/each-problem/blob/45b87a6f9ef6d1d20d8e759f5d1bee19168de05e/erdos-600/interior-fiber-transfer-obstruction-complete-multipartite.md) characterizes positive balanced quadratic moves when some vertex can absorb two units. With only one unit per fiber, there is a different exact classification. It applies to every induced eligible subgraph H of a cap-one base: every edge of H is in *at most* one triangle of H, and H's edges need not all be triangle-supported internally.

Use balanced signs x_v∈{−1,0,1} with Σx_v=0 and quadratic gain Q_H(x)=Σ_(uv∈E(H))x_ux_v. Each sign may be reversed, so a strictly positive Q guarantees a strictly positive lift-edge gain after choosing the favorable sign of the linear weighted-degree term.

**Theorem.** A positive unit quadratic move exists if and only if H contains one of these induced graphs:

    2K₂,     P₄,     K₂ + 2 K₁.

Thus when a positive move exists, four moved fibers always suffice. The complete list of graphs with no positive move is:

- an independent set;
- a complete bipartite graph K_(a,b) with a,b≥1, with zero or one extra isolated vertex;
- a triangle, with zero or one extra isolated vertex;
- a paw (a triangle with one pendant vertex).

This is a classification of the quadratic obstruction. A linear gain due to unequal weighted degrees can still exist in one of the blocked shapes.

## Four-site witnesses

Put plus signs on the endpoints of one edge and minus signs on the other two vertices. For 2K₂ the gain is 2. For P₄ choose the two end edges as the plus and minus pairs; the gain is 2−1=1. For K₂+2K₁ the gain is 1. These moves are legal in a weighted lift whenever the four selected fibers are at least two and the original upper cap is b: changes by one keep all fibers between 1 and b+1. Every lifted edge keeps the original page carrier, so the quadratic argument is a valid adjacent-cap construction, not just an unrestricted adjacency calculation.

## Classify the remaining cap-one shapes directly

Assume the three induced witnesses are absent. There is at most one nontrivial component, since edges in distinct components give 2K₂, and at most one isolated vertex if H has an edge.

A connected triangle-free, induced-P₄-free component is complete bipartite. Indeed fix a vertex v. Its neighbor set A is independent; every nonneighbor in its component is distance two, as a shortest path of length at least three contains an induced P₄. Two nonneighbors x,y cannot be adjacent: some common neighbor of v and x is not adjacent to y by triangle-freeness and would give the path v–neighbor–x–y. Finally each nonneighbor x is adjacent to every vertex of A, since one joined vertex and one missed vertex of A would give an induced path x–joined–v–missed. This proves the bipartition.

If a component contains a triangle T, an outside vertex sees at most one vertex of T, since an edge of T already has its unique page. Every exterior vertex of that component must see T: otherwise the first distance-two vertex, a distance-one neighbor, its attachment in T, and a second vertex of T give an induced P₄. Two exterior vertices attached to different triangle vertices also force an induced P₄. If they are not adjacent, go between them through their attachments. If they are adjacent, use both exterior vertices, the second one's attachment, and the third vertex of T. Hence all attach to the same triangle vertex. There is no edge between exterior vertices, as it and the opposite edge of T would form 2K₂. At most one pendant vertex can remain, since two together with the opposite edge of T would form K₂+2K₁. An isolated vertex cannot accompany the paw, for the same reason. This proves the list.

## Why the listed shapes really block every larger unit move

For a complete bipartite component write X,Y for its shore sums. Its gain is XY. With at most one isolated vertex and global balance, X+Y∈{−1,0,1}. Two integers of the same strict sign cannot have such a sum, so XY≤0. On the triangle with at most one isolate, use Q=(S²−Σ x_i²)/2≤0 since its total S is in {−1,0,1}. For the paw, write a for the sign at the universal center and u,v for the signs on the opposite triangle edge. Balance gives Q=−a²+uv. If a is nonzero this is at most zero. If a=0, the remaining pendant sign cannot offset u=v=1 or u=v=−1, so uv≤0. The independent case is immediate.

A triangle plus two isolated sites already has a legal positive unit move (edge versus two isolates), but a paw or a complete bipartite graph plus one isolate does not. Thus the single extra headroom unit in the two-unit theorem truly removes additional obstructions.
