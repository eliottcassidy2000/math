# Every 3-tree has an induced rainbow square-sum labeling in any rank order

Start from [Euler’s two-contact compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/6bbdf8febb3ee427b36742aed6d9fb932a7cf5f3), the [three-contact rank gate](https://github.com/eliottcassidy2000/abstract-structures/commit/17df5c8b378bae41b8b61fa963ffe5f90ad5e0b0), and [Euler’s square-sum K4 with four positive-rank triples](https://github.com/eliottcassidy2000/abstract-structures/commit/06d3ec46e2e4d9af6178b4be25870dfc374b5c57). The fixed-seed construction keeps using old triples; the missing move is transferring the rank guarantee to triangles containing the newcomer.

A 3-tree is built from K4 by repeatedly attaching a new vertex to all three vertices of an existing triangle and to no other old vertices. **Every finite 3-tree has distinct positive integer labels of any prescribed total rank order, with a square sum exactly on its edges, all edge sums pairwise distinct.** No polynomial cap is asserted. This is not all 3-degenerate graphs or all partial 3-trees.

## Moving the gate

Call a triangle with distinct positive rational labels a,b,c live if y²=(X+a)(X+b)(X+c) has positive rank over Q. For a live triangle there are infinitely many new labels s in any positive open rank interval that touch exactly a,b,c and miss any prescribed finite list of other old labels, by [doubling and fourth-contact finiteness](https://github.com/eliottcassidy2000/math/commit/6be6efd753ac63c41e434c86e7e7cf927c0dd010). We show that only finitely many of these choices fail to make each of the three replacement triangles live.

For (a,b,s) use the old third vertex c as a point. Write s=t²−c and
```
E_t: Y²=(X+a)(X+b)(X+t²−c),   P_t=(c,Kt),   K=√[(c+a)(c+b)].
```
The old square-sum triangle guarantees K is positive rational. At t=0 the curve is smooth, with three distinct roots −a,−b,c. The section P_t specializes to the nonidentity two-torsion point (c,0). It is **not torsion over Q(t)**: if it had order m, the double section would be m-torsion and specialize to the identity. In a small real neighborhood in the smooth family, multiplication by m has nonzero fiber derivative m at the identity, so the implicit function theorem gives a unique nearby solution of [m]Q=O, namely the identity section. Hence 2P_t would coincide with the identity on a real open interval and therefore generically. But the generic Y-coordinate Kt is nonzero, so P_t is not two-torsion. This is just torsion-injectivity under good characteristic-zero specialization, made explicit for this family.

By [Mazur’s torsion theorem](https://www.numdam.org/item/PMIHES_1977__47__33_0.pdf#page=125), the orders of rational torsion points on specialized E_t belong to a fixed finite list. For each such m the equation [m]P_t=O cuts a proper closed subset of the smooth parameter line over Q because P_t is not generically torsion. It has only finitely many solutions; singular t account for finitely many more. Thus all but finitely many rational s with the prescribed contacts make (a,b,s) live. Apply the same argument to the other two pairs. Remove the finite failures, old labels, and choices where a new edge sum repeats a previously used square. The three new edge sums cannot coincide with each other since a,b,c are distinct. Enough choices remain to put the newcomer in the required interval.

## Starting the induction without a repeated square

The known Euler K4 on (18530,38114,45986,65570) has positive rank on every triple, but it has a repeated square (18530+65570=38114+45986). So do **not** use that K4 as the rainbow seed. Keep just one live triangle from it. Its three edge sums are necessarily distinct. Apply the movable-gate construction once to add its fourth vertex, excluding the three old square values and the three replacement-triangle rank failures. This gives a genuinely rainbow K4 with all four triangles live. Reassign its labels to the named initial K4 in the desired relative rank order.

Now proceed along the given 3-tree construction. All existing triangles stay live since their labels are unchanged, each newcomer gives exactly the desired three contacts, and each new triangle is live by the lemma. The prescribed total rank always leaves a nonempty positive open interval compatible with all vertices assigned so far. At the end multiply by one common integer square clearing all denominators, preserving ranks, square/nonsquare incidences, and distinctions between edge squares. This handles arbitrary changes of attachment triangle, unlike the previous fixed seed and independent-shore constructions.

The same induction works from any already labeled core whose future attachment triangles are live, with a finite list of additional forbidden sums. To keep every edge square distinct in the enlarged graph the core must itself be rainbow; otherwise only new repeats can be prevented.
