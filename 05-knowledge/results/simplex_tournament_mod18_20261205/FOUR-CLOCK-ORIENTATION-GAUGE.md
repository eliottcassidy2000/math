# Keep a comparison rule, not six frozen arrows

This extends [the digit-clock S4 obstruction](RADIX-FOUR-COLLATZ-AND-DIGIT-CLOCKS.md), [the radix-four valuation tournament](FOUR-LAWS-FRACTAL-TOURNAMENT.md), and the inherited [switch second-moment geometry](../spanning_switch_second_moment_geometry_20261205/README.md). For switching terminology see [Babai–Cameron](https://doi.org/10.37236/1516).

## 1. Transport the orientation with its viewpoint

The decimal inversion and mod-11 cube cycle generate S4 on the four digit addresses. A fixed labeled orientation is not invariant. A family is easy: for a frame g, let T_g=g·T_0. The same comparisons in the transported frame need not be the same directed arrows in a fixed chart. The issue becomes what one must remember after forgetting all or part of the frame. If taking the exact orbit of T_0, the number of distinct images is 24/|Aut(T_0)|; the strong and transitive seeds have 24, and the cyclic triangle plus a source or sink has eight.

## 2. The exact four-state cut/converse quotient

For skew signs a_ij on the labeled four vertices, take the three Pfaffian terms
```
t = (a_01 a_23, −a_02 a_13, a_03 a_12).
```
These are indexed by the three opposite-edge matchings. Under a cut switch all three terms receive the same multiplier, the product of the four vertex signs. Under global converse all three are unchanged. Under relabeling the three are permuted, with the common factor sign of the permutation (use the exterior two-form expression of the Pfaffian). Therefore the projective sign triple [t] is a complete invariant of cut plus converse: there are four possible [t], each attained by sixteen of the sixty-four orientations because the three matchings use disjoint edges. The cut group has eight elements and global converse is independent of it: a cut cannot reverse every edge of a triangle. Thus the combined action is free with orbits of size sixteen, proving completeness.

There is **one fixed class** under the two clocks: [t]=[+++] with |Pf|=3. The other three classes, |Pf|=1, are indexed by the exceptional term of the triple, hence by one marked matching. They form a transitive three-orbit under S4. The exceptional fixed class consists precisely of a cyclic triangle plus a source or sink: compute t for one such board (all terms equal up to common sign) and count the 4×2×2 such boards. Each has three directed Hamiltonian paths. The former strong four-vertex seed and the transitive seed both have |Pf|=1, so neither can take this fixed-class shortcut without changing seed. They can instead carry the matching as an extra mark.

This describes minimality in the stated quotient, not a no-go theorem for all possible orientation summaries.

## 3. One sign remains when converse is not free

Fix an exceptional board T. For every g in S4 there is a unique compensation by a cut (modulo global negation of vertex signs) and a converse bit ε(g) which brings g·T back to T. Because the cut group is normalized by labels and converse is central, ε is a group homomorphism. Swap two vertices of the cyclic triangle, fixing the apex. This reverses the three triangle edges while leaving the three apex edges unchanged, so compensation needs global converse and a cut at the apex. Therefore ε(g) equals permutation parity. Even motions are compensable by cuts alone; odd motions are not. In the exact cut-only quotient this gives two states, swapped by both of our odd clock generators.

This is not the earlier Legendre determinant, but it is a rigorous relative-sign analogue: throwing away the converse bit preserves the reduced class and discards the sign picked up by changing frames. A loop that returns the marked permutation to identity has zero net converse bit; a loop in the smaller quotient can still have an odd lift.

## 4. Recursion can be numerically frame-blind without globally sewing the cuts

Build a depth-d lexicographic address tournament. At each node of the radix-four tree independently choose any of the sixteen exceptional representatives. All resulting tournaments have the **same ordered path-cover counts**, including their Hamiltonian counts, at fixed d.

Proof by induction. A spanning ordered path cover with k slots (empty slots allowed) projects to an ordered list of k directed walks on the quotient, by replacing maximal runs within one child by that child. For child i, if the list uses it v_i times, the choices at those positions are exactly its ordered covers by v_i nonempty paths. Assignments are independent because all arcs between children are fixed by the quotient. Thus only the child path-cover profiles enter. By induction they are all identical. Relabeling the quotient does not change the walk enumeration with identical profiles. Taking its converse just reverses each walk, keeping every visit count. Since all the exceptional quotients are isomorphic up to converse, the induction closes.

At depth one the k-slot polynomial is k^4+2k² (only the marked triangle has a nontrivial odd-cycle contribution); the nonempty profiles are (3,18,36,24). At depth two the apex-child cover must be contiguous and at the beginning or end. The other three children follow the cyclic quotient. For t total cyclic-child visits, t=3,...,12, there are three starting children, and the visit numbers are floor((t+2)/3), floor((t+1)/3), floor(t/3). Multiply the corresponding three nonempty profiles, then by three for the initial child and by three for the apex-child path count. The resulting order-16 Hamiltonian count is 1,388,745 for every one of these choices.

Local compensation at the first differing digit is **not** the same as a single cut/converse on all leaves. For example at depth two change just one child nontrivially and leave every other arc fixed. A pure global cut preserving the child's outside contacts would force all its vertices to have the same cut sign, so it could not change an interior arc. A global converse followed by a cut could not preserve the unchanged triangle among leaves outside that child: a cut cannot reverse all three of its edges. The recursion preserves the classification and the path-count readout even though the leaf-level oriented object may change by more than a global switching operation.
