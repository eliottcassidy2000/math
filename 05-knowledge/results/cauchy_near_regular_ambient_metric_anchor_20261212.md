# An untouched vertex certifies the ambient metric on even near-regular tournaments

## Result

For two locally transitive near-regular tournaments on 2k vertices, their distance in the full unlabelled tournament metagraph is the minimum Hamming distance of the k completion bits over the 2k twisted shifts. Every minimizing ambient vertex bijection preserves the intrinsic anti-twin matching. In fact every ambient geodesic stays in the completion locus. Thus the diameter and shells recently computed for the intrinsic metric apply in the ambient metric as well.

More generally, for any two *marked* locally transitive tournaments with a vertex incident to no disagreement, there is a locally transitive path flipping each disagreeing arc exactly once and no other arc. Hence for arbitrary unmarked locally transitive endpoint classes, ambient and intrinsic distance agree whenever the ambient distance is less than n/2.

## The anchor lemma

A locally transitive tournament has a signed transitive chart: in a projective cyclic order cut at one vertex, A_ij=s_i s_j for i<j, with s_i in {+1,-1}. Moving the cut past a vertex negates its sheet sign, and simultaneously negating all signs changes nothing. This is the chart in [Brouwer's classification](https://ir.cwi.nl/pub/6805/6805D.pdf). Conversely every signed transitive chart is locally transitive: among the in-neighbors or among the out-neighbors of a fixed vertex, the two groups to its left and right each have constant sign, are internally transitive, and have all cross-arrows in one direction.

Cut both charts at an untouched vertex a, place a first, and choose s_a=+1. In either chart the sign of any other named vertex i is A_ai, hence it is the same in both charts. The disagreement set is therefore precisely the inversions of the permutation from one order to the other. Sort by adjacent inversions, keeping the signs attached to the named vertices and never moving a. Each swap reverses only the swapped arc and the current chart is still locally transitive. A disagreement graph with d<n/2 has an untouched vertex because at most 2d vertices are incident to its edges.

## Every optimal bijection preserves the matching

Use [Euler's near-regular pair chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797056610870339?thread_ts=1797042152.319319): on a cut that does not split a pair the signs come in opposite adjacent pairs, and the pair arcs can be chosen independently. The matching is intrinsic [by the anti-twin criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797056676592099?thread_ts=1797042152.319319). Write q for the minimum completion Hamming cost over twisted shifts. Matching the pair slots realizes q, and q<=floor(k/2) by comparing a shift and its complemented word. This includes k=1, with cost zero. Let an arbitrary minimizing ambient bijection give distance d<=q. There is an untouched vertex by the anchor lemma.

In the two anchored charts the sign multiset is the same. This forces the *same matching phase in slot coordinates*. If the cut does not split a pair, the counts of the two signs are equal. If it splits a pair, the first and last signs are equal (the twist makes the original opposite signs equal across the cut); all other signs form opposite pairs, so the counts differ by two. In that wrap case the last signs also agree across the two words, since the first sign at a does.

Write P_x(r),P_y(r) for the number of plus signs in the first r slots of the two anchored chart words. Every ordinary adjacent swap changes only one prefix count, by at most one. Thus the anchored inversion sort takes at least
  S = sum_{r=1}^{2k-1} |P_x(r)-P_y(r)|
steps. Because the pairing phases coincide, S is exactly the number of pair slots with opposite resolutions. In the wrap case the wrapping pair contributes zero. This count is the cost of a valid pair-preserving alignment: match projective pair slots after rotating to a boundary, and keep the sheet signs fixed while resolving each differing internal arc. Equivalently this is a candidate twisted-shift comparison, so q<=S. We have d<=q<=S<=d, all equal.

In the sort every step must now lower the remaining prefix discrepancy by exactly one. No pair boundary can ever be crossed: its prefix discrepancy starts at zero and changing it would increase the discrepancy. Swaps of equal signs cannot occur either. Therefore only internal swaps occur, and the original ambient bijection sends matched pairs to matched pairs. The exact disagreement set is contained in the matching, not merely the same size as a matching-supported optimum. Any shortest unmarked ambient path can be lifted to consecutive single-arc flips starting from a fixed labeling; its final labeling is necessarily optimal, so it flips only these matching arcs. All intermediates are again completions.

The argument uses the earlier carousel's marked two-sheet model, the historical arc-swap calibration ([58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469)), conserved baseline / defect split ([420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df)), and extracting a surviving common core ([c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc)), continuing that session rather than treating each read as a new session. It resolves the ambient question for the even near-regular locus, not for all local-transitivity pairs above the anchor radius. No implication for global absolute shtukas or pointwise Pollock is asserted.

## Finite check

Enumerated all 10,368,392 placements through k=4, iterating both marked completion words and every permutation of their 2k vertex labels. Of the placements with cost no larger than the independently computed twisted Hamming bound, all 524 attained equality and preserved every matched pair. The proof has no finite-order restriction.
