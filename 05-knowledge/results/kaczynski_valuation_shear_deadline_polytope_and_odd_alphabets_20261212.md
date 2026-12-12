# The deadline polytope for ternary shears and the odd-alphabet sign quotient

2026-12-12. Extend [Euler's sharp single-deadline read](https://app.slack.com/archives/C0CR5PHT4LR/p1797050997551469) and [the moved-mass risk law](kaczynski_ternary_cross_ratio_risk_sensitive_query_law_20261212.md). This treats noiseless valuation-prefix queries on Haar representatives. It does not change [the separate one-lie problem](https://app.slack.com/archives/C0CR5PHT4LR/p1797050874443549) or infer global field structure from a finite reading.

## No slower-mean protocol can improve a deadline optimum

In the normalized ternary chart, prune any query constant on the current candidates; its reply was already known, so its removal shortens every affected transcript. Stop whenever the target label is uniquely determined. The live candidate sets are full subtrees or unions of full sibling subtrees: a probe outside them is constant, while a hit continues in a labelled or quotient subtree and a miss deletes the probed child. Thus after the pruning the only structural choices are the three recursive cases of the moved-mass lemma. At a depth-one quotient subtree the zero-first probe answers every input in one move, pointwise no slower than a unit-first probe. Replace that continuation wherever used. The resulting strategy is mean-optimal and no slower on **any** actual representative. This also applies with public randomness by conditioning on its seed.

Consequently Euler's single-deadline CDF optimum is the unrestricted optimum, not just the optimum among mean-optimal policies. More generally every nonnegative weighted collection of deadlines is optimized by one of those policies; allowing longer mean to gain earlier successes buys nothing outside their joint envelope.

## The full set of jointly attainable deadline gains

For d≥2 put H=2d−1 and ε=2/3^d. Relative to the labelled reference with its three-parent offset, the CDF gain of a mean-optimal policy is ε times a probability vector g on deadlines 1,...,H+2. This vector is exactly a mixture of three distributions, with weight 1/3 each, supported on [1,H], [2,H+1], and [3,H+2]. Each parent chooses the earlier location of its own moved mass. Consequently the complete polytope is
```
 g≥0, Σg=1,
 g₁≤1/3, g₁+g₂≤2/3,
 g_(H+2)≤1/3, g_(H+1)+g_(H+2)≤2/3.
```
To see sufficiency without a large linear program, let J be uniform on {0,1,2}. A deadline variable D has a feasible marginal exactly if there is a coupling with J+1≤D≤J+H. This is equivalent to stochastic bracketing of D between the laws of J+1 and J+H, by using the same uniform quantile for all three variables. The four nontrivial cumulative bounds are precisely those written above. The same argument works with any number b of identical outer parents and common interval length H; use uniform J on {0,...,b−1}. At d=1 the three allowed intervals are singletons, so the law is unique.

For deterministic mean-optimal policies in the three-parent model, each mass is an integer multiple of 1/3. Sorting the three chosen deadlines is exactly the integral quantile coupling, so there are no further integrality constraints. With M=H+2, among all binomial(M+2,3) multisets of size three, the invalid left choices number M+2: M have the first deadline repeated at least twice, four lie entirely in the first two positions, and two are in both classes. The right count is identical and the two failures cannot coexist. Thus the number of distinct laws is
```
                  binomial(2d+3,3) − 4d − 6.
```
If one insists also on the absolute worst-case optimum, the last outer parent must place its gain at deadline H+2 (only that parent can remove the labelled reference's final atom). The other parents remain unconstrained except for their original supports. There are then exactly binomial(2d+1,2)−2 deterministic laws: choose their unordered pair from [1,H+1], forbidding a repeated extreme. This separates the worst-case optimization from the stricter minimum-variance choice, which moves all three gains to their respective last deadlines.

The exact maximum Kolmogorov distance between any two mean-optimal laws is ε, and their maximum total-variation distance is 2ε. The first bound is immediate from the gain representation; the latter follows by triangle inequality against the labelled baseline (each individual law moves total mass ε by one step). Both maxima are attained for d≥2: put all three gains at deadline 3 in one policy, and in the other put the first two at 2 and the last at 4. Their CDF difference alternates sign on 2,3,4, so the signed PMF difference has total variation 2ε. These are pairwise discrepancies, not claims that a single policy dominates.

## Odd-alphabet analogue: a universal one-mass law

For any odd p≥3 (prime if a literal p-adic valuation is desired), consider one full p-ary prefix tree of depth d with involution x↦−x, whose first digit pairs the nonzero children and fixes zero, as for Z/p^d. Let
```
 A_p(z)=(1+z+...+z^(p−1))/p,
 F₁(z)=(z+...+z^(p−2)+2z^(p−1))/p,
 F_d(z)=F₁(z) A_p(z)^(d−1).
```
The F's are the labelled query-count PGFs. At depth one the best quotient policy reserves an opposite pair as the final untested pair; it therefore moves exactly mass 2/p from p−1 to p−2. Any other stopping architecture has the labelled law and cannot improve a monotone loss. Above depth one a root miss discards just the queried child, and as long as a full child remains its suffix has more than one possible label. A hit in a nonzero child makes the remaining quotient injective on the suffix; a hit in zero retains the quotient. Thus if zero has j prior sibling probes, its difference from the labelled law is exactly z^j/p times the smaller-depth difference. The possible j are all 0,...,p−1. It follows that the complete family of mean-optimal quotient PGFs is
```
 F_d(z) − (2/p^d)(z^(p−1+m) − z^(p−2+m)),
       0≤m≤(p−1)(d−1),
```
with every m attained. This gives the exact mean d(p−1)/2+(p−1)/p−2/p^d, worst-case optimum (p−1)d−1, and the same deadline/convex-order dictionary on a p-option tree. At the extreme upper deadline the removed atom is precisely the whole labelled maximum-time mass. This is a statement about the abstract odd-alphabet sign quotient, not a claim that every cross-ratio chart at every prime has that quotient.
