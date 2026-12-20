# The Gilbreath parity projection hull takes one majority round at every depth

[Littlewood's local hull](https://github.com/eliottcassidy2000/math/blob/19b49b90eb4b6fc4c52f2b1ea04ad4f0218945cb/research/littlewood-gilbreath-local-projection-hull-and-shallow-parity-runs.md) identifies the binary two-coordinate hull of the condition D^d x=b, where D=1+shift. For d not a power of two it retains only the next power-of-two period P, irrespective of b. General majority closure need not be attained by one vote; here **every member of the pairwise hull is the coordinate majority of three original valid rows**, not of intermediate outputs.

Let L=P/2, so L<d<P. Work first at b=0. A target with period P is a pair of length-L blocks (A,B) repeated. Use the three periodic rows

    (A,A),  (B,B),  (A,not A).

The first two are killed by D^L, since D^L=1+shift^L. The third maps under D^L to the constant one row, killed by any remaining application of D, and d>L. On the first half the majority is A; on the second it is B. For a finite window extend any target in the hull to a P-periodic row, apply the construction, and truncate: this includes windows shorter than P. For b=1, take any finite-window solution t of D^d t=1 and translate all inputs and the target by t. Such a solution exists since the recurrence has leading and trailing coefficient one. It is P-periodic wherever both positions fit, because D^P t=D^(P-d)1=0; translating thus preserves the same pairwise hull. Majority commutes with coordinatewise bit flips, so this transports the construction. The power-of-two case is already majority-closed, being equality or inequality relations on pairs. If the original constraint is vacuous, there is nothing to add.

For a target outside the original relation, the three original rows must be distinct: a repeated input would reproduce itself. A single vote is necessary in that case. This gives an all-depth counterpart to the finite [Gold32 one-round census](https://github.com/eliottcassidy2000/math/blob/e9faca8c087e0b26501ab2ee31a8c076f850ccb7/research/euler-gold32-convex-majority-one-round-census.md). No arbitrary input row is asserted to arise from a prime window.
