# Ordered compatibility forces negative delayed copy covariance

For the iid one-word greedy copy, retain the notation p for the letter law, U(a) for a's legal targets, u(a)=p(U(a)), h(a)=1/u(a), and Gamma=E h. Let G be the step length, D=G-h(a), and B the sum of h(x)-Gamma over the newly exposed letters in that step. Conditional on request a, the B letter sums use G-1 misses and one hit. Since E(h-Gamma)=0,
\[
C=\mathbb E(DB)=\Gamma^2-\sum_a p_a h(a)\mathbb E[h(X)\mid X\in U(a)].
\]
In particular the delayed covariance is an exact directed difference:
\[
C=-\operatorname{Var}(h)-\sum_a\sum_{b\in U(a)}
 p_ap_bh(a)^2\,[h(b)-h(a)].
\]

## When compatibility is a preorder

If a can land at b and b can land at c, transitivity says a can land at c. Hence U(b) is contained in U(a), and h(b)>=h(a). With full support, the inequality is strict whenever a can land at b but not conversely. Consequently the double sum is nonnegative, and it vanishes precisely when the equivalence classes are incomparable. This identifies a strict nested-structure contribution, over and above the variation of single-letter costs.

Using the same-word functional CLT, for any disjoint intervals in source time the limiting increment covariance is nonpositive: it is C times the total overlap when one interval is contracted by the factor Gamma. This can be strictly negative even with identical stationary type frequencies and identical clock speeds. The lagged covariance vanishes for a preorder exactly when the equivalence classes are incomparable and their total probabilities are uniform.

The terminal index variance obeys
\[
V_{\rm same}=V_{\rm independent}
 -\frac{2}{\Gamma}\left[\operatorname{Var}(h)+
 \sum_{a,b\in U(a)}p_ap_bh(a)^2(h(b)-h(a))\right].
\]
Here the sum means all a and all b in U(a). It follows that identifying source and target can only suppress index fluctuations in this class; the suppression is strict for every nontrivial comparable pair. Nonetheless the variance never vanishes in a genuinely delayed copy. Indeed
\[
V_{\rm same}=(1-1/\Gamma)\mathbb E[D^2]+
 \Gamma^{-1}\mathbb E[(D+B)^2]>0
\]
if Gamma>1. The first term is the fast part of the scan not yet reused by the slow head, and E[D^2]=E[h^2]-Gamma>0 in that case.

## A minimal sign reversal

On three equally likely types take U(0)={0,1,2}, U(1)={0,1}, U(2)={0,2}. Then h=(1,3/2,3/2), Gamma=4/3, and C=+1/12. The delayed overlap now *amplifies* index fluctuations: the independent variance 5/9 becomes 49/72. This cannot happen with induced embeddability, which is transitive. No reflexive relation on two types can reverse the sign, since all such relations are transitive.

The sign criterion is for the index clock. Weighting physical layer sizes creates additional delayed covariances and does not follow from this scalar sign alone.
