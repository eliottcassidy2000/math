# Exact clumping at linear erasure budgets for IID tapes

Let X be an IID Bernoulli(p) tape, 0<alpha<p<1, e=floor(alpha k). An anchor A_i means its predecessor is 1 and the next k bits contain at most e ones. Write p_k=P(A_i), and take N_k consecutive starts with N_k p_k tending to mu in (0,infinity). [Weil's adjacent-anchor obstruction](https://github.com/eliottcassidy2000/math/blob/a21f155aa591eb0339e7db6e2d6a80cfefa1bc5c/research/weil_gilbreath_linear_erasure_anchor_poisson_counterexample.md) and [Hardy's variance calculation](https://github.com/eliottcassidy2000/math/blob/df4162a88674a04d777879f9d1cb575b7f3ffa20/research/gilbreath-iid-linear-erasures-nonpoisson-anchored-count.md) identify dependence at this scale.

The count converges to a compound Poisson law of cluster intensity mu*theta, where
```
theta = (p-alpha)^2 / (p^2(1-alpha)).
```
In particular the limiting chance of no anchor is exp(-mu*theta). The formulas below give the entire cluster size law, rather than assuming clusters are runs of consecutive anchors.

## A walk conditioned on a named anchor

Put u=alpha(1-p), d=(1-alpha)p, t=u/d<1. Given A_0, the spare budget e minus the number of ones converges to G with P(G=h)=(1-t)t^h. Indeed successive downward binomial probability ratios converge to t and are bounded above by t+o(1). Given the mark count, a fixed number of first bits is a sample without replacement; it converges jointly to IID Bernoulli(alpha), independent of G. Incoming bits remain IID Bernoulli(p) and independent. Thus the local limit for positive lags is a walk H started at G with successive increments U_i-V_i, with U_i~Bernoulli(alpha), V_i~Bernoulli(p), all independent. An anchor at step i is exactly U_i=1 and H_i>=0. Let J be the total number of these future anchors. It is finite almost surely by negative drift.

Let f(h) be the chance of no future anchor started at slack h. When h>=0 a departing 1 always creates an anchor, hence f(h)=r f(h-1), where r=d/(alpha+d). When h<=-2 the walk must first hit -1, which has probability t^(-1-h) by the geometric gambler's ruin formula (laziness does not matter). At -1 an up move creates an anchor, a hold is safe, and a down move continues, so (u+d) f(-1)=d f(-2). Substitution gives f(-1)=1-t. Therefore
```
P(J=0) = sum_{h>=0} (1-t)t^h f(h)
       = (1-t)^2 r/(1-tr)
       = (p-alpha)^2/(p^2(1-alpha)).
```
For fair bits at alpha=1/4 this is 1/3, so the true void probability is exp(-mu/3). A consecutive-run correction would not count returns after an interruption.

## Uniform decay and independent blocks

For 1<=l<=k, condition on A_0 and on the original count W<=e. The first l departing bits are hypergeometric. For any positive lambda their sum D_l satisfies E(exp(lambda D_l)|W) <= (1+alpha(exp(lambda)-1))^l: expand the product over subsets of the l bits and use (W)_j/(k)_j <= alpha^j. The entering count is independent binomial(l,p). The initial slack has a uniformly bounded positive exponential moment by the same downward-ratio bound as above. Thus P(A_l|A_0) <= C exp(-c l): ignore the predecessor condition and apply Markov's inequality to the current slack, choosing lambda small enough that (1-alpha+alpha exp(lambda))(1-p+p exp(-lambda))<1. Beyond k the anchor events are independent.

Divide the scan into blocks of b=floor(p_k^(-1/2)) tested starts separated by k+1 discarded starts, dropping a terminal partial block. The probability of hitting a discarded start goes to zero: p_k decays exponentially, k/b tends to zero, and b p_k tends to zero. The full blocks are independent.

For any j>=0 and any block containing Z anchors, there is exactly one anchor with exactly j later anchors in the block if Z>=j+1, and none otherwise. For an anchor at least m slots before the end of a block, the conditional probability of any later anchor beyond the next m slots is bounded by C' exp(-c m)+b p_k. The at most m starts at the right edge cost at most m p_k. First send k to infinity at fixed m, then m to infinity, using the local walk. This yields
```
P(Z>=j+1)/(b p_k) -> P(J=j).
```
In particular P(Z>0)/(b p_k)->theta. The limiting size C of an occupied block satisfies P(C>=j+1)=P(J=j)/theta. This survival sequence is thus decreasing, tends to zero, and gives all size probabilities by differences. Independent multiplication of the block probability generating functions gives the claimed compound Poisson limit, and E(C)=1/theta by summing the survival sequence. The walk definition or its one-dimensional recursion computes the entire limiting distribution. No prime-gap independence, hidden-state positivity, or varying-depth wall claim is made.
