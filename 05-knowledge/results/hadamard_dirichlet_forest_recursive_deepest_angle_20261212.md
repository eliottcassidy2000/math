# The heaviest stick and the deepest angle are different selections

Use the [lower-edge peeling law](https://github.com/eliottcassidy2000/math/commit/78b87d8e86c426406ec569851638d2f451201d75) and its [marked recursive extension](https://github.com/eliottcassidy2000/math/commit/4da61f4369044a6db8a477b19815eb882c119009). Condition the dimensionless forest mean H on H<=epsilon; write L=log(1/epsilon). Peel the size-biased sticks until the residual log-depth falls below rho L, where 0<rho<1. Include the stick that crosses the boundary.

Let Y_i be the base angular value attached to the ith peeled stick, and let r_i be its absolute mass in the original Dirichlet mean. The limiting recursion can be represented by S_0=0 and the arrival times S_j of a rate-k Poisson clock, and independent Pareto(1) marks A_i. The logarithmic position of the ith angle and its absolute mass have joint limits
\[
 \frac{\log(1/Y_i)}{L}\ \longrightarrow_{\rm law}\
        e^{-S_{i-1}}A_i,\qquad
 \frac{\log(1/r_i)}{L}\ \longrightarrow_{\rm law}\
        1-e^{-S_{i-1}}.
\]
Consequently the absolute exponent of its actual contribution r_i Y_i is 1+e^-S_(i-1)(A_i-1). Each of the finitely many peeled contributions is smaller than epsilon in probability, even though the angular coordinate alone can go arbitrarily deeper than epsilon.

For the second limit: at a local residual depth L_j, the fraction carried to the next stick has log inverse L_j-L_(j+1)+o_P(L), by the lower-edge law. The local mass taken by the current stick tends to one, so its log is negligible. Multiplying the previous residual fractions telescopes to L_0-L_j, not a fresh independent sum of absolute exponents. The input recursion gives L_j/L converging to e^-S_j. A fixed-number joint limit extends to the stopped collection by truncating at a fixed number first; the stopping depth has a tight Poisson tail and the boundary is hit with probability zero in the continuous log clock.

## Deepest angle before the residual cutoff

Put T=log(1/rho). The peeled sites in the limit are the initial site at S_0=0 and the Poisson sites 0<S<T. At a site s the absolute angular exponent is Q=e^-s A. For a requested threshold q>=1, all positive sites with Q>q are an independent thinning of rate k e^-s/q. Thus for Q_max, the deepest peeled angle,
\[
 \Pr(Q_{\max}\le q)=(1-1/q)\exp[-k(1-\rho)/q],
 \qquad q\ge1.
\]
Conditional on the first absolute angular exponent being y>=1, the probability a later stick beats it is 1-exp[-k(1-rho)/y]. Therefore the first stick supplies the deepest angle with probability
\[
 \frac{1-e^{-k(1-\rho)}}{k(1-\rho)}.
\]
The first stick carries almost all the physical mass but need not make the sharpest angular choice. In a later record, the thinning intensity displays exactly the cost of its smaller residual depth. The law is for fixed rho after sending epsilon to zero; it does not control a simultaneously growing number of actual peeled levels at a moving rho.
