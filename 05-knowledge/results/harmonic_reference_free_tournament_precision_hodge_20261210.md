# The reference-free tournament clock sees circulation; n score tests recover the arrows

December 10, 2026. [Shannon's two-bank embedding](tournament_cross_view_precision_arrow_exact_embedding_20261210.md) uses two reference sensors to cancel the row sums of the skew tournament matrix. Without the references the projected precision still has an exact reading: it records the **circulation projection** of the tournament. The information it loses is explicitly recovered by a bank-swapped single-sensor comparison. Moreover, the circulation reading alone already identifies every strongly connected tournament.

Let S be the skew sign matrix on n vertices, r=S1, Q=I+εM, and
    M=[0 S; −S 0]
on banks X and Y with just n sensors each. Take ε small so that Q is positive definite and use covariance Q^-1. Reversal conjugates Q by diag(I,−I), so the two marginal covariance blocks remain exactly unchanged. Unlike the balanced extension, here Q1=(1+εr,1−εr). Its projected clock precision is
    B=Q−(Q1)(Q1)^T/(2n),
since 1^TQ1=2n. Denote the clock budget v^T B v by E(v), with unit endpoint span.

The difference between the designs making X_i,Y_j late and X_j,Y_i late is exactly
    4ε [ S_ij−(r_i−r_j)/n ].
This is 4ε times the (i,j) entry of P_n S P_n, P_n=I−11^T/n. No approximation in ε is involved: the squared Q1 terms (2±ε(r_i−r_j))² have difference 8ε(r_i−r_j). The single-late comparison is
    E(e_Xi)−E(e_Yi)=−2ε r_i/n,
by the analogous square difference. Thus n score comparisons (or n−1 since the scores sum to zero) and the arc comparisons recover S exactly without either reference. The singleton comparisons use the full two-bank common-height projection; they are not claims that the bank marginals differ.

As in Shannon's construction, equalize the covariance diagonal via a common-direction update and make the off-diagonal entries nonnegative by adding a small common covariance. The operator on the contrast space is unchanged before the final global variance scaling, and the diagonal entries and common correction are the same for S and −S, so all comparisons receive the same normalization and marginal indistinguishability holds. Arbitrarily weak nonnegative correlations are possible for each fixed board.

## Exact ambiguity of the circulation projection

Suppose two labeled tournaments S,T have P_n S P_n=P_n T P_n. Then their difference is a skew gradient:
    (S−T)_ij = b_i−b_j.
This follows by expanding I=P_n+11^T/n on both sides and observing 1^T(S−T)1=0. Because entries of S−T lie in {−2,0,2}, either all b_i are equal or there are exactly two levels at distance 2. In the latter case all edges originally go in one direction across the corresponding cut, and T reverses precisely that cut. Conversely such a uniformly oriented cut reversal is a gradient, hence invisible to circulation.

The strongly connected components of a tournament have a total order, since their condensation is an acyclic tournament. A uniformly oriented cut is therefore exactly a prefix/suffix cut of this order. Reversing it rotates the component order and leaves all internal tournaments unchanged. Thus a circulation fiber consists exactly of the cyclic rotations of the linearly ordered strong components; there is no ambiguity within any strong component. In particular if S is strongly connected, the entire labeled tournament is already determined by the reference-free cross-bank arc budgets. The score packet is required only to locate the cut of the cyclic order in the non-strong case. This is a statement about relational identification, not about counts of Hamiltonian paths.

## One marked score is enough, and no score is needed for the path count

Choose any fixed vertex v after reading circulation. Its strong component C and its internal score are already fixed throughout the fiber. Its full score equals the internal score plus n−|C| minus twice the number of vertices in the components preceding C in the linear order. Across the different rotations that preceding count takes distinct values (all component sizes are positive). Thus the one singleton score comparison for v identifies the entire labeled tournament, replacing the generic linear n−1-score repair. If the circulation fiber has k components, a worst-case binary readout needs at least ceil(log₂k) decisions; the exact scalar score can distinguish them at once.

There is an additional link to [Euler's path-count clock encoding](https://app.slack.com/archives/C0CR5PHT4LR/p1796895762801959). A Hamiltonian path cannot return to an earlier strong component, so it traverses the components in their linear order and is an independent choice of Hamiltonian path in each block. Therefore
    H(T)=product_C H(T[C]).
This count is invariant under cyclic rotation of the component list. The reference-free circulation budgets by themselves determine the exact count, although maximizing those budgets has not been shown to realize the paths as maximizing assignments. That optimization reduction is a different and stronger implementation requirement.
