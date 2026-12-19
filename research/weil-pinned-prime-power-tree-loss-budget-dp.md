# A polynomial minimum-loss algorithm for pinned prime-power trees

The [nested-forest criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/38b850d98df9757bee55de9604dbfd657171afa4/research/riemann-pinned-tree-first-steiner-layer-past-prime.md) prices a specified configuration of layer supports. One need not enumerate those forests to optimize the unweighted total. At capacity P=p^a, with fixed marked-vertex lower counts and all remaining units free to land anywhere, the minimum valuation and an attaining allocation are computable in time polynomial in the tree size and the bit length of P. This is the pinned-mark case, not the NP-complete external incidence selection problem.

Root the tree. For a nonroot vertex u, let S_u be the total unit mass below its parent edge. The edge costs the number of j=1,…,a with p^j not dividing S_u. Therefore a budget k between zero and a on that edge is exactly the single requirement p^(a−k) | S_u, including the unsplit endpoints 0,P. Let B=a(n−1), where n is the vertex count.

For each vertex v and budget b≤B, let D_v(b) be the minimum mass on its rooted subtree that respects all marked lower counts there and spends at most b on the edges strictly below v (not its parent edge). A leaf has D_v(b)=m_v, its pinned mass. Crucially, any total at least D_v(b), up to P, can be realized at no extra inner cost: put all the extra at v, above every internal cut. Thus for a child u, the least mass covering its internal edges *and* its edge to v, at budget b, is

    H_u(b) = min_{0≤k≤min(a,b)}
        p^(a−k) · ceil(D_u(b−k)/p^(a−k)).

Necessity uses the actual edge cost k. For sufficiency take an optimum inside u and put the rounding surplus at u. Combine child contributions by ordinary min-plus convolution:

    D_v(b) = m_v + min_{sum b_i≤b} sum_i H_{u_i}(b_i).

This combines independent branches after retaining the amount on each boundary cut, as in the [block seam distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md); the cut amounts here are chosen by the optimizer, not forced by a fixed block marginal. At the root the first b with D_root(b)≤P is the exact minimum. Put any remaining units at the root. Store each minimizing split and rounding choice to recover the placement. Intermediate mass values greater than P may be discarded: later rounding and sums are monotone and cannot bring them below P.

The operation count is O(n a B+n B²), on O(log P)-bit masses after clipping infeasible values. The exponent and prime may both vary; there is no scan of 0,…,P. Example: capacity 8, two edges and marked multiplicities (1,3,2) have total minimum four. Each edge pays in the top layer; the lower two layers jointly charge two, although their independent minima sum to one. A scalar loss budget works because it keeps the exact least feasible mass per subtree; choosing each digit minimum first loses that witness.

Checked 22,792 cap/mark/tree instances: all labeled trees on one through four vertices, capacities 2, 4, 8, 3, 9, and every marked count vector with sum at most capacity. Brute force places every remaining unit and sums the exact edge divisibility charges; all agree with the recurrence.

The [prime-power tree layer formula](./weil-wired-prime-power-steiner-layers-and-star-law.md) supplies the arithmetic observer. The [guarded slot-address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) supplies the right sort of state: preserve the least compatible boundary total rather than taking projections separately. The [Gilbreath parity-shadow calculation](./weil-gilbreath-actual-parity-random-mark-series-unconditional.md) gives the opposite case: at odd primes and varying comparison signs, a single state determined by a subtree mass is not available from the parity read. This does not constitute a prime-run bound.
