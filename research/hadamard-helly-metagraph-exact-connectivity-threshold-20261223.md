# Exact connectivity threshold of sharp Helly shape metagraph (pass 134)

Directory 000073: operational technology excluded. Independent theorem continuing the [deformation metric](https://github.com/eliottcassidy2000/math/commit/7f3f0974813f90beefe0c4e717c024d7a1370283). This answers the natural global question left by the many isolated shapes at small swap budgets.

For k>=3 coprime odd directions d_1<...<d_k, define h_i=(d_i−1)/2. Form graph on the full coordinate-permutation shape quotient, joining two nodes if physical representatives are within b mark swaps. Then the graph becomes connected for the first time at exactly

    b=h_(k−1), the second-largest half-leg.

Moreover at this threshold it has diameter at most 2(k−2). There is a constructive path from every support to the all-lines-at-one-junction star costing at most k−2 moves, each involving relocation of one leaf at physical cost h_i<=b.

**Lower.** For b<h_(k−1), both largest chosen coordinate lines cannot change identity in any physical move, as the previous distance theorem proves. So their geometric intersection relation (intersect or disjoint) is invariant through every step, including after coordinate relabeling. There exist valid sharp shapes where they intersect (the full star) and shapes where they are disjoint (the three-line path with any third axis as middle, attaching them at two distinct marked positions along that middle line; remaining axes can attach at either junction). Every middle axis has >=2 marked sites, so construction respects its cap. Hence graph disconnected.

**Upper.** Keep largest line d_k fixed. Choose one of its existing marked junctions as target X. Root the line-junction incidence tree there. Maintain a connected core consisting of the not-yet-moved portion plus all lines already attached at X. Repeatedly choose a leaf line in the remaining rooted tree away from the root junction; its descendants have already been moved to X, so it is a leaf in the current full shape. Move its h_i private marks to the line of the same direction through X. Since it was a leaf, deleting it leaves the other lines connected, and every unused direction coordinate on that connected core is constant; the replacement meets the core only at X. Quota exactly retained, with h_i swaps. Every move acts on a line different from d_k, so h_i<=h_(k−1). Continue until all are attached at X. At least two lines already met at X initially, so no more than k−2 axes needed to move. The reverse sequence is valid too; route any two shapes via the star. This is an explicit normalizing rule rather than a state-space search.

Corollary: a weighted path to the star from a given shape costs <=sum over axes not incident to chosen root junction h_i. Minimize over the junctions on the largest direction. This is the actual mark transport cost, not merely the number of shape moves. At smaller budget, intersection data among frozen large directions distinguishes at least two disconnected components and can carry additional invariants.

Examples 3,5,7 connects at budget2 (after K3+isolated at budget1); 3,5,7,11 connects at3; 5,7,11,13 connects at5. More generally a vast largest order has no effect on connectivity once the second-largest one can be moved, because the largest becomes the fixed root.

## Atlas roots
- [Compulsory-star opening batch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/compulsory-star-intersection-two-batch-tree-search.md): fixed center and directed tree budget.
- [Centered Ferrers splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md): retain common future site while relocating one branch.
- [Collatz interior checkpoint coverage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-interior-checkpoints-ternary-slot-coverage.md): an immobile named register forces invariant separation.

This is a precise finite version of the user's topology-versus-rule cube discussion: connectivity is not inferred from compactness; an explicit leaf relocation normal form supplies the steps. It proves the bound on this metagraph only and has no P=NP or Collatz consequence. Gauss's use of a common giant core is the closest peer structural connection.
