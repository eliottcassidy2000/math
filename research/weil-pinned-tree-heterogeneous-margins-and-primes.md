# Pinned trees with unequal capacities and edgewise scoring primes

[Hadamard's arbitrary-capacity two-borrow test](https://github.com/eliottcassidy2000/math/blob/fac4fca47bb4a6c56dd7da8cbaf0a87401f06f82/research/hadamard-pinned-tree-arbitrary-capacity-kummer-dp.md) extends the [loss-budget recurrence](./weil-pinned-prime-power-tree-loss-budget-dp.md). The same algorithm in fact permits different row margins, different edge-leg capacities, and a different scoring prime on every edge. The fixed-demand inputs are binary encoded. One may also assign nonnegative rational prices to the individual borrow positions; then the [scaling approximation](./weil-pinned-tree-layer-weight-knapsack-fptas.md) still works. This does not optimize several primes on the same cut.

Let R_v be the margin of row v, m_v its fixed minimum number of units, and N_e the margin of the leg whose allowed rows are the endpoints of tree edge e. The free units may be placed anywhere, with total unit stock forced by the margins. For a rooted tree compute

    H_v = sum of row margins in the subtree − sum of internal edge-leg margins.

Let S_v be the units assigned inside that subtree. The parent leg e must give the subtree H_v−S_v units; hence the feasible cut interval is H_v−N_e≤S_v≤H_v. Symmetry of the binomial multiplier lets us use x=S_v−(H_v−N_e) and charge v_{p_e} binom(N_e,x).

Use D_v(b) as before: the least subtree unit count respecting marks and all inner edges with budget b, *excluding* its parent edge. Local balance at v is open until the parent contribution is supplied. In this provisional subtree one can raise the total without changing inner cuts by putting extra units at v. On processing a child u, for each allowed edge budget k find the least x in [0,N_e] satisfying

    x ≥ max(0,D_u(b−k)−(H_u−N_e)),
    v_{p_e} binom(N_e,x) ≤ k.

The contribution to the parent is H_u−N_e+x; minimize over k and convolve the child budget tables. At the root test D_root(b)≤H_root, and fill the surplus at the root. Balances follow since H_v=R_v+sum_u(H_u−N_{vu}), and each child cut subtracts the complementary share of its parent leg. Negative cut offsets are harmless; the child's minimum stock is nonnegative.

For completeness, the two-borrow digit solver subtracts x from N_e and subtracts the lower bound M from x, reading in base p_e from low to high. Initial and final borrow bits are zero. With incoming bits b,c, a trial outgoing pair b',c' specifies two interval conditions on the digit z:

    b'=1 iff z>N_i−b;   c'=1 iff z<M_i+c.

Keep the smallest feasible z for each transition. Accumulate the first subtraction's outgoing borrows (Kummer's valuation), and store the smallest numeric prefix for each pair of next borrows and score. This is polynomial in the bit lengths without iterating over p_e digit options. The entire exact budget range is at most the sum of the base lengths of the N_e. If borrows have rational prices, the same transitions work with integer rounded digit prices; scale by epsilon times the guessed optimum divided by twice the total number of possible borrow positions. The rounding error and zero-price feasibility argument are exactly as in the linked approximation proof. At fixed edge budget the least admissible mass is still enough, even though the set of admissible masses need not be closed under increments.

Checks: 91,280 combinations of scoring prime, capacity and lower bound up to capacity 160, comparing each possible valuation budget to exact factorial valuations. Separately, 2,400 small heterogeneous trees were checked by exhaustive enumeration of all edge-leg splits against the subtree recurrence with an exhaustive local cut oracle. The [fixed block-cut charge](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md) explains the affine offsets, while the [marked vacancy problem](https://github.com/eliottcassidy2000/math/blob/105b451173b97bf405fa94431d7a6ff7416521d3/research/heraclitus-wired-universal-doubles-vacancy-components-and-equal-profile-barrier.md) shows why this optimizer does not certify reconfiguration between chosen states.
