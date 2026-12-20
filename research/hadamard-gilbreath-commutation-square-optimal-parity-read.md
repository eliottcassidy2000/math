# The commutation-square separator only needs one parity bit per neighbor

For the [quadratic and quartic palette twins](https://github.com/eliottcassidy2000/math/blob/b311d8477ee8454d869a775f98d51a5ccb54c945/research/fermat-gilbreath-surface-power-twins-four-commutator-separator.md), place two independent roots x,y and two independent neighbors z,w. Test the four cross commutations. Write Δ for the positive difference in all-four-pass probability (quadratic minus quartic).

The complete four-bit report has total variation 8Δ, and keeping just the two bits “does this neighbor commute with both roots or neither?” preserves it exactly. In fact one parity of those two neighbor bits preserves all the total variation. In contrast, no procedure that skips even one physical check on any terminal branch can achieve full distance, even if check order is adaptive.

Every proper marginal agrees, by the [sharp three-check theorem](https://github.com/eliottcassidy2000/math/blob/40b37d88afa93162d5c609d5da78e446c94ab650/research/gauss-surface-power-twins-sharp-three-generator-alias.md). Inclusion–exclusion forces the signed law difference at each four-bit word b to be Δ(−1)^(sum b). This gives TV 8Δ and the parity test. The parity of the two agreement bits equals parity of the four checks. An adaptive terminal branch with an unqueried check contains words of both checkerboard signs, so has zero signed mass and loses strictly positive variation. The same holds for private randomization by conditioning on the random seed. Among channels independently compressing the two-bit statuses per neighbor into one bit, a channel retains equality only if it routes the two equal statuses to one output and the two unequal statuses to the other, up to output complements. This follows from equality in the triangle inequality for a signed vector with all four entries nonzero.

## More than two neighbors: exact signed mixture and limit

For s independently sampled neighbors keep the pair status at each. Put N=p^8, a=p^(−2), x_j=p^(j−4), and write P_j=(x_j,a−x_j,a−x_j,1−2a+x_j) in order 11,10,01,00. Roots with a zero quotient image contribute equally; the difference law is exactly

    (N−1)/N² · [ (p²−p) P₂^⊗s − (p³−p) P₁^⊗s + (p³−p²) P₀^⊗s ].

Indeed, each nonzero root imposes two independent linear constraints, and the shared constraint rank is 4−j. Weighting the intersection-dimension histograms and conditioning on the named roots gives the stated mixture. In particular for s=2 it reduces to a signed checkerboard tensor. The law difference vanishes for s=1 because the P_j are affine in x_j and the first two signed moments (orders zero and one) cancel.

As s→∞ its TV tends to (N−1)(p³−p)/N². The upper bound follows by the triangle inequality, and the matching limit follows by separating the three distinct distributions by an empirical frequency test. Even one agreement bit per neighbor attains the same limit: their Bernoulli parameters 1−2a+2x_j are distinct. Hoeffding's bound gives exponential convergence to the limit for every fixed p. The saturation ceiling is far below one because the hidden root intersections coincide in law on most sampled pairs. No prime-adjacency claim is involved.
