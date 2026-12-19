# Planar masks replace exponential tie spacing by face circulations

The [off-forest binary spacing construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3efc3a6c71d0fdc5ecdf91889934e15a85b59918/research/euler-universal-binary-floors-robust-cycle-separation.md) can use polynomial-size valuation floors on planar bipartite masks. Use the signed nonzero-circulation method of [Datta, Kulkarni and Roy](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2008.1346), with an explicit margin for changing each floor by up to B.

Fix a plane embedding, orient each edge from the row shore to the column shore, and give every bounded face clockwise circulation 1+B times its boundary length in the sense of the formula
```
face charge = 1 + B · length(boundary).
```
These charges can be assigned by a spanning tree of the planar dual rooted at the exterior: on a dual parent edge transfer the sum of charges of its child subtree, with the sign matching the face boundary. All primal edges outside those dual-tree edges get zero. Signed face equations hold by telescoping, and every edge weighting z_e has absolute value at most W=F+2B E, with F the number of bounded faces and E the number of edges.

For a clockwise simple cycle, interior face charges add and interior edges cancel. The summed face lengths are at least the boundary length, so its circulation is strictly larger than B times that length. Thus even after independent edge perturbations from [−B,B], every cycle has nonzero alternating weight. Distinct minimum perfect matchings on a named minor would differ on alternating cycles; each such cycle could be flipped in either matching, so each would have to have zero circulation. This proves uniqueness for every named minor simultaneously, including minors with different sizes and support.

To preserve the strict order originally imposed by baseline integral floors c_e on perfect matchings of each *fixed named minor*, set
```
new floor = L c_e + W+B+z_e+epsilon_e,
where |epsilon_e|<=B and L>2r(W+B).
```
Here r bounds matching size. The offset ensures nonnegative floors; the sum of constant offsets cancels in a comparison. The scale prevents any strict original gap from reversing. A baseline-tied cycle is resolved by the face margin; a cycle with nonzero baseline weight cannot be reversed or canceled by that margin plus the bounded perturbation. Therefore choosing all leading residues equal to one works even over F2. This chooses floors, not residue units for a fully prescribed floor profile.

**Rectangular grid.** On a subgraph of a grid, use the circulation of the full unit-square grid: put zero on horizontal edges and put a signed (4B+1) times the horizontal coordinate on vertical edges (the sign converts upward orientation to the bipartite convention, and choose global sign for clockwise positivity). A grid cycle has circulation (4B+1) times its enclosed unit-square count, at least 1+B times its perimeter in the sense of the inequality > B·perimeter. This reduces W to (4B+1) times the width, even when the mask omits whole interior patches. It supplies robust finite local comparisons, not an arithmetic transport theorem.
