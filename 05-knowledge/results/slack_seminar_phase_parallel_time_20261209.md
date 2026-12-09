# Exact parallel depth of a clipped phase ledger

December 9, 2026. Continues the [reachable phase records](slack_seminar_reachable_phase_deficit_profiles_20261209.md), the seminar's serial realization result, and [the base-five phase-cut carry](base5_phase_cut_fractal_and_tensor_carry_20261209.md).

Let phase i have A_i initial tokens, B_i final tokens, and quota g_i on the outgoing edge i→i+1, with A_i+g_(i−1)−g_i=B_i≥0. In a parallel round, any number of tokens may move but no token crosses more than one edge. All indices below are cyclic, including repeated phases for times exceeding q.

By round T+1 any schedule has used edge i at most min(g_i,A_i+X_(i−1)(T)) times, where X counts earlier crossings. The greedy simultaneous schedule uses equality: move every token at i up to the remaining quota on that edge. Induction shows this schedule dominates every other schedule at every edge and time. Iterating the recurrence expands into the minimum of the quota g_i, the initial-token sums plus one earlier quota, and the initial-token sum with no quota. Every intermediate term A_i+⋯+A_(i−j+1)+g_(i−j) is at least g_i because its difference is the sum of the corresponding final occupancies. Thus the exact cumulative count is

    X_i(T)=min(g_i, Σ_(j=0)^(T−1) A_(i−j)).

The first T for which every backward interval sum is at least its quota is the optimal parallel depth. If the total rank is R>0 and the phase order q, then q·ceil(max_i g_i/R) rounds suffice. The serial number of token-edge moves is Σg_i; these are distinct objectives. For a clipped ledger use its reconstructed start A, not the original start that might have been forgotten. With one token and every g_i=b+1, this reduces to the sharp serial depth q(b+1). The recurrence was checked on 103,500 small generated edge/time cases. It assumes no capacity limit per edge other than its total quota and does not apply as written to disjoint-edge scheduling.


## A canonical balanced list at fixed endpoints and full quotas

Order the initial and terminal tokens on the periodically lifted line, with a_(i+R)=a_i+q and b_(i+R)=b_i+q. Choose an order among identical-position tokens. Any forward path assignment with the given flow gives a periodic bijection pi:Z→Z, pi(i+R)=pi(i)+R, and b_pi(i)≥a_i. The total travel in one interval of R indices is the prescribed Σg_j.

If pi(i)>pi(i+1), interchange their targets, and all periodic translates of that pair. The two new travel lengths stay between the old two and have the same sum, because a_i≤a_(i+1) and the two old targets appear in the opposite order. In particular both are still nonnegative, and a two-coordinate averaging step decreases the length vector in majorization order. The sum of squared integer displacements (pi(i)−i)^2 over a period strictly decreases under this operation, including an interchange across the period boundary. Thus these steps terminate in an increasing periodic bijection, necessarily pi(i)=i+s. Its total travel is Σ_(i=1)^R(b_i−a_i)+sq, which fixes s uniquely. The flow has not changed: on a circle, two integral edge-count arrays with the same endpoint divergence differ by a constant winding, and the sum of travel fixes that constant.

Consequently the sorted cyclic matching has a length vector majorized by that of every path assignment with the same full ledger and endpoints. It minimizes every convex additive cost and the maximum path length simultaneously. For the corresponding marked monomial transport these lengths are its Smith exponents; the statement concerns this monomial sector, not arbitrary linear comparisons. The parallel optimum at unlimited bandwidth from the first section is also the maximum length of this balanced matching. Finite bandwidth remains a separate constraint.


## Exact obstruction for signed tolls

For any periodic assignment of real edge tolls, use a lifted coordinate U accumulating those tolls. For starts a≤b≤c≤d and endpoints c,d, both matchings are forward legal. Subtracting the sum of squared signed travel lengths for the ordered pair from that for the crossed pair gives exactly

    2 [U(b)−U(a)] [U(d)−U(c)].

This follows by expansion; the toll on the middle overlap between b and c cancels. If all tolls have one sign (zeros allowed), U is monotone in physical phase order, and the preceding uncrossing proof works for every convex function of signed travel lengths, either directly or after negating all coordinates. Conversely if there are two opposite-sign edges, put the two starts at the ends of the first edge and the two destinations at the ends of the other edge, shifting by a whole lap if needed to put it later on the lift. The two legal assignments have the same total edge flow, but the squared signed cost is strictly lower for the crossing. Thus a fixed signed toll has the universal ordered optimizer for every endpoint/flow problem iff it has only one sign. A signed relational comparison and a positive-length Smith balancing can genuinely select different assignments even when their local rounds agree.


## Sharp adaptive depth of a non-monomial composition seam

Write the composite in diagonal Smith frames as D_beta U D_alpha for an invertible integral middle alignment U. If V≡U modulo π^N, changing the alignment amounts on the right to D_alpha^(-1) (U^(-1)V) D_alpha, which is an integral unit if N is at least spread(alpha). On the left the analogous bound is spread(beta), so their minimum suffices to preserve the complete Smith list. More generally require the right-hand (i,j) relative entry of U^(-1)V−1 to have valuation at least max(0,alpha_i−alpha_j); the complementary left-hand condition uses beta. In a phase-marked homogeneous comparison, valuations outside the permitted congruence class are absent, so for a uniform depth use one plus the greatest admissible valuation strictly below one of these thresholds (zero if there is none). Take the better of the two sides. When these integral units are homogeneous, this preserves the phase-marked Smith list, not only its unmarked valuations.

Without phase restrictions the uniform result is sharp for any fixed two Smith lists of equal rank and positive spreads a,b. Arrange their extremal exponents on the same two coordinates in opposite orders, and normalize by extracting their respective common powers on that two-coordinate block. The resulting block is diag(1,π^b) (1+π^w E12) diag(π^a,1). Its first exponent is min(a,b,w) and its second is a+b minus the first. Compare the shear with the identity at w=min(a,b)−1. The other coordinates do not change, so the whole Smith multiset changes. A single homogeneity restriction can skip the depth w and reduce the minimum admissible precision; it does not justify a uniform constant independent of both spreads.


## Exact triangular absorption and the bare shortcut

Write L and R for upper-unitriangular alignments absorbable on the left and on the right. In entry (i,j), respectively require valuation at least b_ij=max(0,beta_j−beta_i) and a_ij=max(0,alpha_i−alpha_j). If working equivariantly, regard the ideals inside the homogeneous character modules, and replace each threshold by its first actually allowed valuation. Fix the cheaper side for each slot, breaking ties deterministically.

There is an exact normalized factorization test for U=L R in these two triangular groups. In increasing j−i, subtract Σ_(i<k<j) L_ik R_kj from U_ij. Put the residual entirely on the cheaper side and make the other entry zero. It must satisfy the cheaper bound. If a factorization existed, this normalization can always be performed: multiply L on the right and R on the left by inverse elementary shears in their intersection. To kill the more expensive entry take that entry as the shear (or its negative, on the other side). It lies in the intersection because its ideal is the smaller of the two. The change leaves all shorter slots and all other slots of the same width alone, while preserving the product. Thus the recursive test is necessary and sufficient for this triangular factorization. It need not be necessary for equality of two Smith lists under arbitrary basis changes.

A bare-entry threshold shortcut is universally valid for this fixed assignment of sides iff t_ij≤t_ik+t_kj on all increasing paths of two hops for which (i,k) is assigned to the left and (k,j) to the right, where t is the cheaper effective threshold. These are the only terms in the normalized residual. The inequality implies every such term is deep enough. Conversely if it fails, take a seam whose only nonzero off-diagonal entries are these two at their minimal allowed valuations. Every bare entry passes, but residual (i,j) is minus their product, of strictly too low valuation. This is exactly the path correction that cannot be discarded; no conditions on left-left or right-right paths are needed for this normalized-factor test.
