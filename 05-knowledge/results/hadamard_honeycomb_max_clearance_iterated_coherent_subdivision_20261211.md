# Maximum-clearance honeycomb subdivisions can fold recursively

[The straight stretched hexagon](https://app.slack.com/archives/C0CR5PHT4LR/p1796994204256669) realizes maximum clearance at area \(\sqrt3(rs+rt+st)/2\). [Euler's bent (2,2,2) optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796994234582859) improves that endpoint area. The same coherent bend works **recursively on every induced bipartite subgraph of the triangular lattice**. Subdivide every unit edge into two while scaling all old positions by \(\sqrt3\) rather than by 2. The result is again an induced bipartite lattice graph. No unintended unit contact is created.

For a honeycomb subdivision \((r,s,t)\), iterating \(j\) times gives parameters \((2^j r,2^j s,2^j t)\), the same maximum clearance \(\sqrt3\), and area per combinatorial cell
\[
 \frac{\sqrt3}{2}\,3^j(rs+rt+st).
\]
That is \((3/4)^j\) of the straight realization's area at the same stretch lengths. In particular the balanced family of lengths \(2^j\) has an area upper bound of order \((2^j)^{\log_2 3}\) instead of quadratic. This is an upper bound, not a claim of optimality beyond the first bend.

## Exact local lift

Use the triangular lattice \(\mathbb Z+\mathbb Z\omega\), \(\omega=e^{i\pi/3}\), and let \(L=1+\omega\). Keep every old vertex \(Lx\). Give the old graph a bipartition and orient each contact from its plus endpoint to its minus endpoint. For a contact \(x\to x+u\), with \(u\) a lattice unit, insert the single new vertex \(Lx+u\). Its two prescribed links are \(u,\omega u\), so its two neighbors are a distance \(\sqrt3\) apart. All old-to-old distances scale by \(\sqrt3\). The new graph is bipartite by old versus new vertices, ready for the same lift again.

Check unintended contacts after translating and rotating so the old edge is \(0\to1\) in complex coordinates and the new vertex is 1. The old scaled vertices adjacent to 1 would be \(L\) times \(0,1,\omega^{-1}\). The third site cannot be occupied in the old graph: both its unit contacts to the old endpoints would form a triangle, contrary to bipartiteness and inducedness. The only other original edges that could give the *same* new site 1 are the other two directed edges of that same original triangle, also impossible.

For new-to-new contacts the following finite table gives every possible second oriented original edge, in axial lattice coordinates \(a+b\omega\). The original endpoints are \(0=(0,0)\) plus and \(e=(1,0)\) minus. Each row lists the axial coordinates of the **new** neighboring site, then all possible ordered plus-to-minus original edges yielding it:
\[
\begin{array}{c|lll}
(1,-1)&(0,-1)\to(0,0)&(0,0)\to(1,-1)&(1,-1)\to(0,-1)\\
(0,1)&(0,0)\to(0,1)&(0,1)\to(1,0)&(1,0)\to(0,0)\\
(2,0)&(1,-1)\to(1,0)&(1,0)\to(2,-1)&(2,-1)\to(1,-1)
\end{array}
\]
Every candidate either assigns a site both colors or puts two old sites of the same color at unit distance. This can be read directly using the six unit directions \((1,0),(0,1),(-1,1)\) and their negatives. The other three unit neighbors of 1 belong to the old sublattice; the table is exhaustive since a candidate source must satisfy \(Lx=z'-u\) for one of the six units. Thus neither new contacts nor coincidences are possible. All other lattice distances are at least \(\sqrt3\).

## Period and area

The stretched hexagonal boundary graph is bipartite: each hexagonal face has even perimeter \(2(r+s+t)\), so every finite cycle, being the mod-two sum of enclosed face cycles, has even length. A translation either preserves or swaps its global bipartition; pass to the color-preserving subgroup if necessary, of index at most two. The lift is translation equivariant on that subgroup, with the physical translation lattice multiplied by \(L\), determinant three. When an index-two cell is needed the area and number of combinatorial cells double together; the stated area per cell remains unchanged. Later lifts use the old/new coloring, already preserved by all lifted translations. Clearance is exactly maximal because inducedness makes every nonedge at least \(\sqrt3\), and a degree-three vertex supplies the three-contact upper bound \(\sqrt3\).
