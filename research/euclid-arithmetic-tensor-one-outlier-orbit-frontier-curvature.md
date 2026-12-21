# Weighted scalarization recovers the one-outlier frontier at mass 11

The unbounded [mass-two obstruction](https://github.com/eliottcassidy2000/math/blob/bf690ea40e3e8ae3510782d962581052570a7e55/research/euclid-arithmetic-tensor-unbounded-two-orbit-unsupported-frontier.md), also obtained for the doubling clock by [Cauchy](https://github.com/eliottcassidy2000/math/blob/2f0114eb04e423725d75d8de18e3f8c876369bfe/research/cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md), reverses at higher mass within the one-outlier family. Keep the same two sign-pair orbits and omissions of absolute indices 1 and 2. Restrict split inputs to (m-1) at the origin and one unit at d.

**Theorem.** For every integer m>=11 and every such odd two-orbit clock, every nondominated distance in this family uniquely minimizes some positive weighted combination of the two orbit leakage costs. The Pareto distances are exactly the same as at mass two. The continuum omitted-cost curve is strictly concave for m>=11; for each 3<=m<=10 it has exactly one inflection. This inflection statement does not assert exactly which discrete distances are supported at those masses.

## Proof

Let A=4(m-1)/m². A character read at x contributes
```
f_m(x) = -1/2 log(1 - A sin²(pi*x/p)).
```
Full orbit totals are still constant because the signed absolute indices are all hit once; hence minimizing orbit leakage is maximizing the corresponding omitted costs. The function f_m increases strictly on [0,p/2], so the same distance dominance proof applies. On its nondominated branch set u=-cos(2*pi*d/p), which increases as d does and lies in [0,1). Write a=A/2, B=1-a, C=1-A. The omitted values are
```
F(u) = -1/2 log(B-a*u),
G(u) = -1/2 log(C+A*u²).
```
As F is strictly increasing, regard G as a function of F. Its first derivative is
```
dG/dF = -4*u*(B-a*u)/(C+A*u²).
```
The derivative of the unsigned fraction has numerator
```
B*C - 2*a*C*u - A*B*u².
```
For m>2 it starts positive, is strictly decreasing for u>0, and ends at 1-7A/2+2A² at u=1. Therefore G(F) is strictly concave throughout if A<=(7-sqrt(17))/8, and otherwise has exactly one change from concavity to convexity. Since A decreases with integer m>=2, A=0.36 at m=10 and A=40/121 at m=11, this is precisely the threshold m>=11.

Strict concavity makes every interior point the unique maximizer of lambda F+mu G for its positive tangent slope ratio lambda/mu=−dG/dF. Endpoints can be selected by more extreme ratios. This applies on the actual finite Pareto distance set without any limiting argument. At m=2 the same derivative expression with C=0 gives the contrasting convexity away from u=0, explaining why only endpoints are supported there.

**Scope.** This is a positive scalarization theorem over one-outlier measures, not over every integral split at higher mass. The [scalar all-mass optimizer](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) for uniform total leakage does not by itself establish one-outlier reduction for all choices of caps or weights.
