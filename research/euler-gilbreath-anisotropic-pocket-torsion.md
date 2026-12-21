# Unequal-width unread pockets: exactly which coordinates survive contact

The [uniform thickening theorem](https://github.com/eliottcassidy2000/math/blob/fadfc8ce8b923f594c51e8d9385d069fb5e8c862/research/shannon-gilbreath-thickened-unread-hypergraph-torsion-touch-threshold.md) extends to a coordinate-by-coordinate contact law. Let a run over at least three distinct squarefree masks of the same cardinality on m≥3 colors. Give color i its own positive scale R_i and fix a common nonnegative shift b. At total width K, use the pocket

    b+(R_i a_i)_i + Comp(w_a),   w_a=K−sum b−sum_i R_i a_i,

assuming every free width w_a≥1. Discard constant mask coordinates from the following test, since their terms are common to every anchor. For each varying coordinate i put

    W_i=max{w_a : a_i=0}.

The torsion is precisely that of the original squarefree incidence presentation with the columns i satisfying R_i≤W_i deleted, keeping the common constant column. Equivalently impose x_i=0 for those colors before computing the old quotient. This description gives the integral group, not just its order.

## Proof

For each pocket, unit transfers identify its derivative nodes (i,b_i+R_i a_i+t) for 1≤t≤w_a. If two masks agree in one coordinate then their corresponding intervals share their first node, even for unequal free widths. The mask agreement graph is complete minus at most a matching (only bitwise complements disagree everywhere), hence it is connected. All pocket derivative nodes therefore have one common value λ.

In the additive presentation replace each unmerged slope by its difference from λ and the constant by the constant plus Kλ. This is an integral change of coordinates before removing the common gauge. A common shift of the constant absorbs the lower-corner b. Each pocket anchor now reads C+Σ a_i B_i, where B_i sums the noncollapsed derivative differences in positions b_i+1 through b_i+R_i. The free part of the anchor contributes zero because all of its slopes are merged.

If R_i≤W_i, a zero pocket collapses the entire block, so B_i=0. Otherwise its last node is unmerged: all zero intervals end before it, and all one intervals start after it. The private endpoint has coefficient 1, permitting an integral pivot that replaces it by B_i. This can be done independently in every surviving color. Unused nodes contribute only free summands, proving the formula.

The contact thresholds are neither based on total geometric overlap nor forced to be simultaneous. One useful invariant: erasing exactly one varying coordinate does not change the torsion. Indeed every original relation has the same number k of color variables, so the change x_j→x_j−x_i (j≠i), C→C+kx_i separates x_i as a free summand. With several erased coordinates, the effect is instead to identify their old variables with one another in this gauge; those identifications can kill torsion. Thus a first private endpoint can disappear without changing the group, even though erasing all varying endpoints always leaves a free quotient.

This is an integral unread-register calculation, not a statement about consecutive-prime observations.
