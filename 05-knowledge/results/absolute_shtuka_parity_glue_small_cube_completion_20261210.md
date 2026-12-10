# Complete parity-block central displacement: the four small cubes

December 10, 2026. Extends the [two-odd cancellation construction](absolute_shtuka_two_odd_cube_glue_20261210.md) and the seminar's [cube-shadow lemma](https://github.com/eliottcassidy2000/math/commit/83f9152eb8c3aae9c9f47a1ae6157fe8e9f8e5e2). Within the pairing of the plus-type **parity detector** and the **standard first-coordinate coarse blocks** (allowing every order of the \(2n\) coordinate generators), the exact maximum central displacement is
\[
 \begin{array}{c|ccccc}
 n&2&3&4&5&n\ge6\\ \hline
 \text{displacement}&4&7&13&19&2^{n-1}+2.
 \end{array}
\]
All examples have the minimum total lattice rank and preserve the essential residual augmentation obstruction. The upper bounds allow arbitrary equivariant glue subspaces in this pairing.

## Upper bounds

The rank of a glued graph is at most the even dimension \(2^{n-1}\) plus the dimension \(t\) of its projection to odd coordinates. In the first coarse generator's action, the rank is at most one since only the first trivial block coordinate can move. The corresponding detector generator is injective on a coordinate summand of the odd space of dimension \(2^{n-2}\), and zero on its complementary summand. Thus \(t\le 2^{n-2}+1\). This gives the needed \(t\le2,3,5\) for \(n=2,3,4\).

For \(n=5\), four odd pivots would have at least eleven even neighbors, exceeding the ten coarse rows. Indeed let \(h\) be the number of input pairs at distance two. Each such pair shares two neighbors, others share none. If \(h\le4\), subtracting pair overlaps alone gives at least twelve. If \(h=5\), the distance-two graph has two triangles, each giving a triple intersection; there is no fourfold intersection, so the count is at least twelve. If \(h=6\), all four triple intersections are nonempty and the fourfold intersection has size at most one, giving at least \(20-12+4-1=11\). A triple of pairwise distance-two vertices has a unique common neighbor because the two two-coordinate changes from a fixed vertex share exactly one coordinate. The cube-shadow lemma transfers the bound to arbitrary odd subspaces. Thus \(t\le3\). The same lemma using three pivots gives the established \(t\le2\) for \(n\ge6\).

## Small construction certificates

Encode a cube vertex by its binary number. For coordinate \(i=0,\ldots,n-1\), generator \(2i\) acts upward from odd vertices with bit zero there, and \(2i+1\) acts downward from odd vertices with bit one. Each sends its live source \(s\) to \(s\mathbin{\mathtt{xor}}2^i\). A row pair \((g,u)\) means generator \(g\) is next in the coarse ordering and that row is assigned to even target \(u\); a dash is unassigned. Use all even vertices plus the listed odd sources as the detector glue subspace.

| \(n\) | Odd sources | Ordered (generator, assigned target) pairs |
|---|---|---|
| 2 | 1, 2 | (0,3), (2,–), (3,0), (1,–) |
| 3 | 1, 2, 4 | (1,0), (3,3), (5,6), (2,–), (4,5), (0,–) |
| 4 | 1, 2, 4, 7, 8 | (7,0), (1,6), (3,5), (4,12), (5,3), (0,9), (2,10), (6,15) |
| 5 | 1, 2, 4 | (1,0), (3,3), (0,5), (2,6), (4,9), (5,12), (7,10), (6,18), (9,20), (8,17) |

There are three direct certificate checks. Assigned targets are exactly the neighbor union without repeats (sizes \(2,4,8,10\)). Each target is assigned an index no later than any generator sending a listed source to it. Finally, among all odd inputs, the counts of active assigned diagonals that are nonzero are respectively \(\{2:2\}\), \(\{1:2\}\), \(\{7:4,8:4\}\), and \(\{1:2,4:2\}\), written as input:count. Thus the diagonal sums vanish identically, not just on the selected sources.

By the earlier construction, these checks give the lift: map targets to assigned trivial rows and the remaining even vertices to independent protected character coordinates; prescribe each odd source's list of action differences by the table. First-coordinate blocks realize every list with the stated ordering constraint. Diagonal parity lets each lift have augmentation zero and precludes a fake fixed frame after gluing. Injectivity follows because the joint kernel of the detector differences is exactly the even span: independent odd sources have independent signatures in the assigned rows, while the remaining even directions lie in the protected kernel of the character-sum map. The center sees the full glued subspace. Together with the two-odd family this completes the maxima in the specified chart.
