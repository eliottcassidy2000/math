# Exact cap for all-positive absolute-difference triangles: a linear 2→3 transition

Independent Gilbreath result following the earlier sharp signed positive triangle cap (5b332ff…). The signed cap grows exponentially with full depth; allowing absolute-value sign changes nearly eliminates that height expense.

Fix q≥1, depth H≥2, and desired final row length L≥1. Consider N=H+L positive integer half-gaps divisible by q, and require that EVERY entry through absolute-value difference depth H be strictly positive. Then the exact minimal possible raw half-gap cap is
C(q,H,L)=q(H+1) for L=1,2;
C(q,H,L)=q(H+2) for L≥3.
For H=0 the cap is q for any L, and for H=1 it is 2q for any L.

Proof: divide by q. Each positive row has minimum at least1, so its maximum falls by at least1 each step. Reaching a positive cell at depth H requires cap ≥H+1. If the cap is precisely H+1, the entire row H equals1, and row H−1 (positive, bounded by2, length L+1) must alternate 1,2 to produce all ones. If L≥3 this alternating row contains 2,1,2. But its input row H−2 is positive and bounded by3. A difference2 forces its two inputs to be 1 and3. Two such differences separated by a difference1 are impossible: the facing endpoints between the two difference2 edges both lie in {1,3}, so their difference is either0 or2, not1. This forces cap H+2 for L≥3.

The upper bounds are furnished by a periodic three-symbol construction. For K≥3, apply cyclic absolute differencing to any ordering of the triple {1,K−1,K}; its three difference values are {1,K−2,K−1}, of the same form with K reduced by1. Repeat that triple along the integer line. If K=H+2, every periodic row through H has positive symbols (ending in multiset {1,1,2}) so ANY window of N symbols works. If K=H+1, rows through H−1 remain positive and row H is a cyclic permutation of {0,1,1}. Choose the initial phase to give one or two consecutive ones at final row, obtaining L=1,2 respectively. Restriction of an infinite periodic tape commutes with finite successive absolute differences on the correctly shortened interval. The H=1 result is the plain alternating 1,2 tape; H=0 is trivial. Scaling by q proves the formulas.

This gives:
- full positive triangle of depth H and one-cell apex requires only q(H+1), versus q·2^H if every signed forward difference is positive;
- a third positive final cell is the exact first place where the cap increases, by only q;
- the extremal construction is cyclic three (degree-two odd triangle), with the equality obstruction a named 2,1,2 edge pattern, not a probability statement.

All these are exact integer-tape results. For actual-prime admissibility at a fixed H,L, multiplying by the product of all primes ≤N+1 makes the 2q-scaled position tuple admissible; imposing composite guards and Dickson would conditionally realize that scaled extremum as consecutive primes. Neither unscaled admissibility nor actual occurrence at the sharp fixed q is asserted. It does not contradict the prior unconditional Banks–Freiberg prime worlds (which use large caps) or prove the distinguished wall. Roots: three-row/tournament chart 2→3 transition, [single broken wrap all-wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/gilbreath-single-seam-all-wheel-obstruction.md), and simplex signed cap (5b332ff…).