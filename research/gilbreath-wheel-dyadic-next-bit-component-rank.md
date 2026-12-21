# Dyadic folds turn the wheel's next-bit register into residue-chain connectivity

Use [the actual wheel difference lattice](https://github.com/eliottcassidy2000/math/blob/53885a4235cb74e732d5e58f9fb12d5d6ce06669/research/gilbreath-wheel-compatible-marked-difference-lattice.md). With N raw half-gaps, active ranks i have independent difference generators g_i(e_(i−1)−e_i). Divide by 2 (the common raw parity word), then reduce modulo 2. Let X_i be the corresponding cumulative coordinate at ranks i=0,...,N, with X_0=X_N=0. It is free exactly at ranks with v₂(g_i)=1, and zero elsewhere in this difference span. A raw divided difference is X_(i+1)−X_i.

For the **formal linear** difference fold of depth q=2^a, the next-bit read is
```
Y_i = X_i + X_(i+1) + X_(i+q) + X_(i+q+1)   (mod 2).
```
This follows from the Frobenius identity for (1+shift)^q and the cumulative incidence. Let Z_i=X_i+X_(i+q) for i=0,...,N−q. Then Y_i=Z_i+Z_(i+1). There is an exact rank rule with no dense elimination.

Build a graph on ranks 0,...,N, with edges joining i to i+q. Its components are the q residue chains. Mark every inactive or endpoint vertex as pinned. To compute rank, first pass from X to Z. The kernel consists of X constant along each chain, with the constant forced zero if that chain has a pin. Thus the rank at this stage is number of active ranks minus number of completely unpinned chains. Passing to Y loses one further rank exactly if the constant all-ones sequence belongs to the image of X→Z. That is equivalent to **all pins within each chain having the same position parity**, since the equation X_i+X_(i+q)=1 forces alternating bits along the chain. This also includes the one-vertex chains, which impose no extra condition.

This result computes the affine difference span of formal linear wall reads on compatible raw prime tapes, not the actual integer absolute-difference row. The latter may require comparison-sign information even though its first parity bit agrees with Rule 90. The proof isolates precisely the one global alternating mode that disappears after the next incidence step; it does not treat all surviving affine vectors as individual wheel paths.
