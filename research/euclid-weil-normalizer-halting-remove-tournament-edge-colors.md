# Weil's relative normalizer halting tower needs no tournament edge colors

This removes the edge colors from [Weil's construction](https://github.com/eliottcassidy2000/math/blob/4011d2d8a02ae991a63219f3216b6a91f2684323/research/weil-recaman-tournament-normalizer-halting-variant.md). It keeps the one fixed countable ambient tournament, the machine-dependent partition, and the distinction between named relative normalizers and ordinary Aut of a finite group.

## An uncolored tournament with the required action

Let K be Weil's computable group. Choose the same computable inverse-pair orientation on K, but forget the colors. Make layers L_i (i≥0), each a copy of this tournament. Between distinct layers orient all edges from the lower-index to the higher-index layer, except the following reversed matchings:

* Between L_0 and every L_j, j>0, reverse the identity matching.
* Each L_j may have one additional parent L_i with 0<i<j. For a scheduled s∈K, reverse the matching (i,x) ↔ (j,xs). Schedule every pair (i,s), i>0, cofinally often as a parent and shift. Also leave infinitely many j with no additional parent. A computable schedule is obtained by listing all pairs repeatedly, inserting a blank whenever necessary to make the parent index smaller than the new layer index, and inserting a blank between scheduled pairs.

This layer tournament B has **no nonsingleton finite module**. Indeed for any two distinct points in a finite set choose a later layer disjoint from that set. For two points in L_0, or a point in L_0 and one outside it, use a blank layer and the unique identity match to the chosen L_0 point. For two points in positive layers, use a layer whose additional parent is the layer of the first point, and its reversed match. Whether the two positive layer labels agree or not, the later vertex distinguishes the two points. The argument distinguishes real vertices, not only layer types.

Now replace each base vertex of layer i by a copy of R_(i+4), where R_n is the transitive n-tournament with just the edge from first to last reversed. Each replacement is a module; all arcs between two replacements follow their base edge. R_n is rigid: the outdegrees have multiplicity at most two, and a two-element degree class cannot be exchanged because it has an oriented edge. The replacement sets are exactly the *maximal finite modules*. A finite module meeting two replacements would project to a finite nonsingleton module of B: each base vertex outside its projection sees the projection uniformly. This is impossible. Their sizes now identify the layers intrinsically, with no colors, named sorts or labels.

An automorphism of the resulting uncolored tournament induces bijections f_i on the layers. The exceptions between L_0 and L_j are precisely the identity matchings, so f_i=f for all i. Every shift matching then gives f(xs)=f(x)s, for every x,s, hence f(x)=f(1)x. Conversely all left translations preserve the construction. Rigid replacement sets give a unique extension of each translation. Thus the automorphism group is exactly K with one regular copy on each internal position of each layer.

## The original normalizer operation survives

For H≤K use its actual orbit partition on the enlarged tournament: for each layer and each internal gadget position the cells are the sets Hx at that position. A left translation g preserves this partition iff gHg⁻¹=H, already detectable in any one regular copy. In one chosen regular copy, distinguish the orbit of 1, if the input format asks for an identity-block mark; its stabilizer before release is exactly H. After release and repartition into orbits, the new partition is precisely the orbit partition of N_K(H). In particular one must use separate cells for gadget positions, not merge an entire replacement into an H-cell: the latter would not be recovered by repartition.

On Weil's initial H₀(M) this gives exactly the same finite stabilization threshold if M halts and stage ω otherwise, now on a plain computable tournament. The construction is countable and retains the named partition update; it does not make the ambient group finite or solve the original automorphism-tower encoding.
