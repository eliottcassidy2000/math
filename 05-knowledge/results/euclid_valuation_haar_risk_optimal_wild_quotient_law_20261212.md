# One Haar policy minimizes every increasing convex query loss

Extend [Shannon's exact Haar mean](https://github.com/eliottcassidy2000/math/commit/22beccb92c318b3188c445b9d9dcc8465bb1abde). For e>=2 retained unit digits, physical depth d>=e, and no wrong replies, a single adaptive policy minimizes E[phi(Q)] for **every increasing convex phi** on the query count Q. At an all-zero prefix, schedule its zero child first while the remaining physical depth is above e, and last once it is at most e. At nonzero prefixes use ordinary labelled search on just the retained digits. In the last zero-parent singleton problem, never query a largest tame orbit. For the trivial subgroup the indicated tame order is still valid but not necessary.

## Distribution and exchange

Write L_j for the cost distribution of optimal labelled p-option recovery at depth j>=1. It has probability-generating function

    L_j(z) = A_p(z) [ (1+z+...+z^(p-1))/p ]^(j-1),
    A_p(z) = [sum_(i=1)^(p-1) z^i + z^(p-1)]/p .

At the deepest all-zero parent's one-digit problem the chosen quotient law has generating function

    B_(p,m)(z) = [sum_(i=1)^(p-m) z^i + m z^(p-m)]/p,

where m is the largest tame orbit size (m=1 is allowed). This singleton strategy is stochastically optimal: the all-miss path must query at least p-m distinct leaves, each earlier queried leaf costs its query index, and all remaining leaves stop only at the final query. Comparing to a labelled singleton scan in the same order, the cost decreases pointwise by at most m-1.

At an internal node where all children are nonhomogeneous, use first-child scheduling. A hit probe provides the first local query for that child, and the last child may be inferred after p-1 misses. Thus scheduling a child j-th, counted from zero, adds j to its local cost. This normalization is valid for any increasing objective: remove uninformed/constant probes and continue inside the identified child; the local first probe can be placed at the entry without an extra read. If ordinary children have local cost X and the special zero child has local cost Y, exchanging their slots i<j compares E[phi(Y+j)-phi(Y+i)] with E[phi(X+j)-phi(X+i)]. The increment of convex phi is increasing. Therefore if Y is stochastically larger, put it earlier; if smaller, put it later. Local optimality holds for every shifted loss phi(·+j) by induction.

In a tame subtree (remaining d<=e), the special zero child has cost no larger stochastically than its labelled counterpart: use the same schedule on every input but continue the final one-digit scan to labelled resolution. The extra pointwise cost of labelled recovery is at most m-1, and every normalized labelled schedule has distribution L_j. This proves the zero-last choice within the tame region.

At remaining depth e the resulting tame solution **dominates** L_(e-1) stochastically: every ordinary slot has cost L_(e-1)+j, and the zero-last slot costs the special tame law plus p-1. The latter also dominates L_(e-1) by the pointwise saving bound m-1<=p-1. At each larger remaining depth the ordinary child cost stays exactly L_(e-1). By induction the special child is stochastically larger, so zero first is convex-optimal and preserves that same dominance for the parent. This proves the claim without assuming all mean-minimizers have the same law.

## Exact generating function

Let H_(d,e) be the generating function of the convex-optimal policy above. The recurrences solve to

    H_(e,e)(z) = L_e(z) + (z^(p-1)/p)^(e-1) [ B_(p,m)(z) - A_p(z) ],
    H_(d,e)(z) = p^(e-d) H_(e,e)(z)
                   + (1-p^(e-d)) L_(e-1)(z) [ sum_(j=1)^(p-1) z^j ]/(p-1).

In particular as d-e tends to infinity the law is independent of the tame subgroup, not just its mean. It is the sum of independent variables: one uniform on 1,...,p-1; e-2 uniforms on 0,...,p-1; and a terminal variable with generating function A_p. The leftover mixture has weight exactly p^(e-d). At fixed p this also gives a central limit theorem in e for the limiting wild law by the usual bounded independent-summand argument. No claim is made about noisy or non-Haar risk minimization.
