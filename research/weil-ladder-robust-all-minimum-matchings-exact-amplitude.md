# Robust minimum matchings on a strip cost only B+1 signed amplitude

On the one-square-wide grid strip with n≥1 squares, require every feasible named minor of the bipartite edge matrix to have a unique cheapest perfect matching after every independent integer edge perturbation in [−B,B]. The optimal maximum absolute integer floor is **B+1**, independent of n. If floors must be nonnegative, the optimal maximum is **2B+1**. This is strictly cheaper on long strips than the [all-cycle circulation requirement](https://github.com/eliottcassidy2000/math/blob/a91cbf5827d232636afe22613a53ce889a05780b/research/hadamard-strip-robust-cycle-floor-exact-amplitude.md), whose optimum grows to roughly 2B in the signed convention.

## Sharp lower bound from one face

In the named minor on the four vertices of one square there are just two perfect matchings. Their difference changes by any integer in [−4B,4B], so its unperturbed magnitude must be at least 4B+1. Signed amplitude A gives magnitude at most 4A, hence A≥B+1. Nonnegative floors in [0,A] give a difference at most 2A, hence A≥2B+1.

## A simultaneous construction and why all larger minors are safe

Give vertical rungs weight −(B+1) and horizontal edges B+1 in the signed convention. In the nonnegative convention take rungs 0 and horizontals 2B+1. In either case, on any square the rung pair strictly beats the horizontal pair after any allowed perturbation. In fact, that one orientation of the strict local inequality on every square is a sufficient certificate, regardless of the specific floors.

Fix a perturbation and any feasible named minor. If there were two different cheapest matchings, their symmetric difference would be a union of alternating cycles. Each simple cycle in a ladder is the boundary of a consecutive interval of squares. One way to see this is to cut between any two consecutive columns: between the first and last columns touched by a cycle, the cycle must use both horizontal edges across every cut, since a cut sees an even number of cycle edges and there are at most two available. So it uses the rungs only at the two ends. The full graph has all intermediate rungs, even if a cycle does not use them. They also lie in the named minor, since both their endpoints are vertices of the cycle and a named minor retains every supported edge between its named vertices.

Each alternating half of the cycle is a perfect matching of these interval vertices. Any horizontal edge in such a matching must occur with the other horizontal edge across its cut: the left portion has an even number of matched vertices. A horizontal pair can be replaced by its two rungs, lowering the cost and preserving the matching outside the square. At least one of the two alleged cheapest matchings has a horizontal edge on the cycle, so this is a contradiction.

Thus the named minimum is always unique, even though some longer alternating circulations **are exactly zero** already before perturbation: for instance, the two-square boundary has two horizontal edges and one end rung in each alternating half. The middle rung makes that boundary irrelevant to minimum ties. This gives an exact example separating a robust minimum test from requiring every alternating cycle to retain a nonzero sum. It does not optimize larger rectangular grids.
