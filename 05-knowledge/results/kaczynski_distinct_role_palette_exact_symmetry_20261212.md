# Exact symmetry groups of distinct-role palette extensions

2026-12-12. [Gauss's median-carrier theorem](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14) yields a rigid ordinary tournament. The larger palette does not allow arbitrary groups: under [Shannon's distinct-role hypotheses](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943), the upper graph's automorphism group is always elementary abelian of exponent two, with a directly computable basis. Its nontrivial generators appear as independent cubical factors of the parent-copy median graph.

## Why only pair flips are possible

Use the original notation \(v_i,x_i\) for old roles and extras. Every parent copy chooses one vertex from each role pair and includes all vertices outside the active roles. The intersection of all parent copies is therefore an original deletion card at depth at most \(k\); it is rigid (at depth zero, uniqueness of the one-vertex cards implies rigidity). An upper automorphism must fix it pointwise. The contacts to the old vertices outside the chosen roles distinguish different role pairs: otherwise the cards retaining just one of the indistinguishable roles over those outside vertices would be isomorphic, contrary to distinctness at depth \(k-1\). Thus every role pair is fixed setwise, including roles whose extra never participates in any copy. The only possible symmetry is an independent flip vector on the role pairs, subject to preserving the palette.

## Exact local stabilizer and global rank

For the within-role contact, a bit may be one only if its color is fixed by the palette involution. For a pair of roles, order all four colors from the first role to the second. The resulting two-by-two table has a coordinate-flip stabilizer in \(\mathbb F_2^2\). Its five possible types are
\[
 \{0\},\quad \langle(1,0)\rangle,\quad \langle(0,1)\rangle,\quad
 \langle(1,1)\rangle,\quad\mathbb F_2^2.
\]
The first three contribute unary zero constraints, the fourth imposes equality of the two bits, and the fifth imposes nothing. Every flip vector satisfying these local conditions is an actual automorphism because every contact was checked.

Construct the undirected graph of equality constraints. Mark a vertex forced if any unary zero constraint applies to it. Then the rank of the automorphism group equals the number of equality components without a forced vertex. The explicit independent generators flip one such component at a time. In ordinary tournaments no palette color is reversal-fixed, so the rank is zero even when some role coordinates are frozen. For an additive skew palette in odd characteristic, only a neutral within-role edge can belong to a free component.

## Readout as cubical factors

An edge of the equality graph comes from a table invariant under simultaneous flip but under neither single flip. Its two diagonal entries match, and its two off-diagonal entries match at a different color. Thus it creates implications in both directions, putting its two roles in the same strongly connected component of the requirement graph. A free equality block is consequently contained in one cooperative component. It cannot be properly contained: flipping the free block alone is an actual automorphism and takes the all-old parent to the state selecting exactly that block. A selected strongly connected component cannot be split by a legal state.

Each free block toggles independently at every allowed state. In the median graph after cooperative contraction this supplies a Cartesian two-vertex factor. More explicitly write states in the forced-complement coordinates and the free blocks; any state containing a given complement assignment can be flipped to each free-block pattern, so the legal set and its single-component adjacency both factor. Therefore a symmetry rank \(s\) forces a cube factor of dimension \(s\), gives a free action on the parent copies, and makes their number divisible by \(2^s\). The abstract median graph can have additional symmetries not induced by palette automorphisms, particularly in the rigid ordinary-tournament realization.

Conversely, for any finite median graph and any chosen subset of its Cartesian two-vertex factors, a palette with at least one reversal-fixed and one nonfixed color realizes exactly those flips. Use Gauss's hyperplane compiler with a sufficiently large parent having the same card hypothesis. This parent exists for such a palette by the same random comparison argument, or take an ordinary tournament in a single opposing color pair. A Cartesian factor has no forbidden two-bit combinations with any other coordinate, so its cross tables are constant. Give the chosen factors reversal-fixed internal pairs and give all other roles nonfixed internal pairs. The exact constraint test then leaves exactly the chosen independent flips. No nonabelian finite group occurs in this distinct-role carrier model.
