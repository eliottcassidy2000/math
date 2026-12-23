# 216 — Ordered multicolor transfer and the sharp obstruction to blind Potts gluing

Dec 23, 2026. Cycle 8/223. [Source 216](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound) transfers a binary local rule from the universal tree to any cubic graph by erasing all lifts of one base vertex at a time and replacing their conditional outputs with common uniform thresholds. Read abstract, intro, tree rule, trade mechanism, transfer proof and open questions. The following extends the transfer and identifies exactly why unordered colors differ from ordered ones. No new numerical bisection constant asserted.

## Ordered multicolor theorem

Let G be finite Δ-regular with universal cover T. Suppose an automorphism-equivariant radius-R rule on T takes labels in {1,...,q}, with prescribed one-point distribution, using independent local labels. Then there is a rule on G with one independent uniform per base vertex, radius at most R, and the same vertex marginals, such that for every edge and every threshold j,

    Pr'[label(u)≤j<label(v) or label(v)≤j<label(u)]
      ≤ the corresponding tree probability.

More strongly, every cost h(|label(u)−label(v)|) with h convex nondecreasing is not increased. The same transfer works for any fixed nonnegative weighted threshold distance d_w(a,b)=∑_{min(a,b)≤j<max(a,b)}w_j.

Proof: use source 216's fiber-by-fiber conditional replacement, but replace a scalar Bernoulli threshold by the inverse conditional cumulative distribution function. Given the remaining variables, write F_v for the conditional CDF at each lift. A shared uniform U gives label F_v^(-1)(U). This is the monotone or quantile coupling. It agrees with each conditional marginal; at threshold j the disagreement is exactly |F_u(j)−F_v(j)|, necessarily at most the disagreement under the old coupling. For convex nondecreasing h of absolute difference, the uncrossing inequality

    h(|a−b|)+h(|a'−b'|) ≤ h(|a−b'|)+h(|a'−b|), a≤a', b≤b',

permits swapping crossing masses in any coupling until it is monotone. Thus the new coupling minimizes every listed cost simultaneously. Repeat through all base vertices. The equivariance under deck transformations and locality follow verbatim from source 216's induction: each erased fiber is replaced by one common variable and does not enlarge any projected input neighborhood. The final labels are equal on lifts.

## Exact balancing correction for ordered labels

Let desired label counts n_1,...,n_q sum to N. If the current counts are N_1,...,N_q, define prefix imbalances D_j=∑_{i≤j}(N_i−n_i). The exact minimum total weighted distance of reassigning labels to achieve the desired counts is

    ∑_{j=1}^{q−1} w_j |D_j|.

Across threshold j at least |D_j| labels must move to the other side. Match the ordered list of current labels to the ordered list of target labels to achieve all these lower bounds simultaneously, without moving unnecessary mass back and forth. By the triangle inequality on each edge, the graph's weighted threshold-cut cost increases by at most Δ times this exact transport cost. Thus the procedure gives a rigorous finite balancing bound rather than requiring a common global label permutation.

If n_i=Nπ_i for the transferred's one-point law π, and p_j=∑_{i≤j}π_i, then use locality: indicators at vertices more than 2R apart are independent. If B is the maximum size of a radius-2R ball of G, Cauchy–Schwarz gives Var D_j≤N B p_j(1−p_j). Consequently the expected exactly balanced cost is at most

    (Δ N/2) E_tree d_w(label(u),label(v))
      + Δ sqrt(N B) ∑_j w_j sqrt(p_j(1−p_j)).

This is sublinear correction for fixed alphabet/radius. It is not a separate guarantee that each threshold simultaneously improves in one realization: the weighted sum is optimized; each threshold individually improves before rebalancing.

## Unordered Potts loss: simultaneous optimal couplings are impossible

For q≥3, take q marginals indexed by i=1,...,q, with distribution i uniform on all colors except i. Each pair has total variation distance 1/(q−1), so each pair independently could be coupled with this disagreement probability. But there is **no common coupling** attaining them simultaneously.

Indeed no outcome can have all q labels equal (the label equal to c is forbidden in coordinate c). Every nonconstant q-label vector has at least q−1 disagreeing unordered pairs. Thus the average pair disagreement is at least 2/q, strictly larger than 1/(q−1). This is sharp: choose a uniform majority color c, give it to all coordinates except c, and give coordinate c a uniformly chosen different color. Each marginal i is exactly uniform on the other q−1 colors since each j≠i occurs with probability 1/q+1/(q(q−1)). The average mismatch is 2/q and symmetry makes every pair equal. Therefore the optimum common-coupling cost is 2(q−1)/q times the sum of independent pairwise optima, approaching two. At q=3 the loss factor is 4/3; at q=5 it is 8/5.

The binary transfer works because threshold order makes its pairwise optimal couplings jointly realizable. The above example explains why the direct Potts extension cannot have the same nonincrease guarantee through arbitrary fiber-erasing steps. It does not exclude a different globally designed q-cut transfer.

## Historical joins

- [March Platonic primes / Fibonacci boundary](https://github.com/eliottcassidy2000/math/commit/290733ddb5d0c95384369aa7afc2816abd): the archive considers the three-versus-five marked symmetry transition. The exact unordered coupling loss above increases from 4/3 to 8/5, with named forbidden colors, not with a Fermat-prime claim.
- [March recurrence and Markov-like 2/3 dynamics](https://github.com/eliottcassidy2000/math/commit/c9e40e7e82595cef03acf8e481689d3c7b25f253): the repeated local update is a genuine transition preserving threshold marginals; the global imbalance depends on the radius, not just local decay.
- [March prime gaps as chord correction factors](https://github.com/eliottcassidy2000/math/commit/d0fca4b6243d5f511c65742325078187e218d53e): weighted threshold lengths can reconstruct a total cost by summing named components, whereas the Hardy–Littlewood gap factors are multiplicative and conjectural as asymptotics. No statistical identification of these objects.

The actual binary tree bisection constant from 216 is unchanged. The new theorem extends to ordered labels and isolates a sharp pure marginal gluing obstruction for unordered colors.
