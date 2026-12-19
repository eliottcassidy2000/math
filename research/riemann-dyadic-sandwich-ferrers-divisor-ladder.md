# A dyadic sandwich whose Ferrers divisor board grows behind a fixed ternary flag

**Status:** Exact finite-board construction for an infinite family. This does not establish twin-prime infinitude, predict primality, or prove Pollock.

## Sources and the shared address

The [twin sandwich tetrahedron](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) keeps both the sign of the blocked flank and the depth at 3. Its 2,4,8 states are upper depth one (with lower unit), lower depth one (the actual prime 3), and upper depth two. The [dyadic simplex archive](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/dyadic_simplex_rank_splits_20261207/README.md) separates those wheel labels from binary-address weights. The [signed diagonal dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md) supplies the design rule: keep the sign and the prime-power level until after comparing readouts. This time the actual numbers on the two sides, not an assigned numbering, supply the marks.

The [golden-norm Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) identifies marked Zeckendorf seeds of norm −D with allocations of the exponents at split primes between the two conjugate prime ideals, after inert parity and the ramified slot are handled. For D supported on split primes, choose one of the two prime ideals above each prime once and for all. Then a seed is genuinely indexed by x=(x_l), 0≤x_l≤v_l(D). Conjugation, followed by normalization back to the seed representative, complements x. This is an order on the *marked allocations*, not a claim that the numerical seed labels are in increasing divisor order.

## Exact realization on the two sandwich flanks

Put n_k=2^(5^k), M_k=(n_k²−1)/3, k≥0. All n_k have the same signed ternary flag as the dyadic center 2: n_k−1 is prime to 3, and n_k+1 has valuation exactly one at 3. Indeed 5^k is odd and prime to 3; 2^(5^k) is 2 or 5 mod 9. The lower flank stops being the unit when k>0. The prime factor 3 is inert over the golden field and would kill the raw norm fiber: it is explicitly removed, not hidden inside the board.

For j≥1 write t=2^(5^(j−1)), P_j^−=t⁴+t³+t²+t+1 and P_j^+=t⁴−t³+t²−t+1. These are precisely the successive lower and upper flank quotients:

    2^(5^k)−1     = ∏_(j≤k) P_j^−,
    (2^(5^k)+1)/3 = ∏_(j≤k) P_j^+.

No packet is divisible by 5: mod 5 each polynomial is (t−1)^4 or (t+1)^4, respectively, and t≡2 mod 5. Every prime l in P_j^− has ord_l(2)=5^j. Indeed its order divides 5^j but if t≡1 mod l then l divides 5. Every prime in P_j^+ has ord_l(2)=2·5^j: 2^(5^j)≡−1 mod l and t≡−1 would force l|5, while all other proper divisors of 2·5^j are already excluded. Thus all packets are disjoint by prime support, every packet has a prime, and all those primes are 1 mod 5. They split in Q(√5). No claim about primality of an entire packet is needed.

The first two layers are

    P_1^−=31,       P_1^+=11,
    P_2^−=601·1801, P_2^+=251·4051.

The first marked seed board has 4 addresses; the second has 64. In general adjoining a level multiplies the board size by τ(P_j^−)τ(P_j^+)≥4, keeping the lower and upper factors separate.

## Transfer the actual incidence, not just the dimensions

For D=M_k and allocation x let d(x)=∏ l^x_l. On two seeds x,y put an entry

    J(x,y) = [ D divides d(x) d(y) ].

This is the zero-product divisor board, including both endpoints to start. Relabel the second seed by conjugation/normalization: y↦e−y, where e_l=v_l(D). Then the entry is exactly [x≥y] in every coordinate. Its full integral incidence matrix is the tensor of the slot chain incidence matrices, all triangular with unit diagonal. In each slot the inverse is the first-difference matrix. With the empty and full allocations removed from both axes, the remaining matrix is still unitriangular in any linear extension of the coordinate order. Its rank over every field is therefore τ(M_k)−2, for k≥1, at least 4^k−2. At k=1 it is 2, and at k=2 it is 62. The endpoint removal matches the proper-divisor convention in the Slack construction.

At the next level, fixing all the new column and row allocation coordinates to the same vector retains a full old incidence subboard **in the conjugated column chart**. The extra levels add actual signed split-prime coordinates; no reordering by the numerical sizes of the seeds is assumed.

For any fixed modulus W, the residues n_k mod W eventually repeat because their evolution is x↦x^5 on a finite set. Taking one periodic phase gives identical fixed-wheel readings of both flanks along an infinite subsequence with unbounded proper-board rank. This is a sharp distinction of observables: no fixed wheel can bound this Ferrers board rank from above on the marked phase. Here the upper flank is actually composite for k≥1, so this is not a route to a twin-prime witness. It is a construction showing why a proof that needs to control individual divisor directions cannot replace the two decorated flanks by just a wheel state.
