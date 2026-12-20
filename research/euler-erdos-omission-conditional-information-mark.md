# Conditioning on named local marks preserves the optimal entropy bit

The [mutual-information threshold result](https://github.com/eliottcassidy2000/math/blob/db7a124727ec01999b683ed9da503df517b74e6e/research/erdos-omission-mutual-information-optimal-valuation-bits.md) optimizes two binary reports in the omission incidence census. The same bits are optimal for the leading *conditional* mutual information after fixing any named values of finitely many other prime reports of positive limiting probability. More precisely the conditioning enters the leading dependence through one scalar shift of the logarithmic denominator.

At two test primes write the limiting report laws as μ,ν, and their signed cutoff corrections as η,ξ. Let C specify one fixed report outcome at each of a disjoint finite set of primes. Write m_C for the product of their limiting probabilities and let b_C be the sum, over those marks, of the ratio of the signed correction to the limiting probability of the observed outcome. Set L=log X+D_lane. Provided m_C>0, the exact conditional law up to error O_C(X^(-1/2)) in total variation is
```
P_X(B_p,B_q | C) = μ⊗ν + (η⊗ν+μ⊗ξ)/(L+b_C).
```
Indeed the joint unnormalized law has bracket (1+b_C/L) μ⊗ν+(η⊗ν+μ⊗ξ)/L, multiplied by m_C. Its total mass is m_C(1+b_C/L), because cutoff scores sum to zero. Division gives the claim. For any fixed further number of disjoint test primes the same proof replaces the denominator in the entire single-score tensor law.

Thus the conditional departure from its product marginals is exactly the rank-one tensor −η⊗ξ/(L+b_C)^2 to that accuracy. The leading conditional mutual information is J_p J_q/(2L^4), where J_i=a_i²/[m_i(1−m_i)] for the test bit of mass m_i and score a_i. This holds for every fixed outcome C of positive limiting probability, so it also holds after averaging over any finite-valued conditioning reports. In particular conditioning cannot improve on the bits [8 divides n], [9 divides n], and [p divides n] at 2, 3, and p≥5 respectively. A cutoff-blind conditioning report leaves even the denominator shift zero for either outcome.

The first effect of conditioning on the information itself can be read by centering at the actual marginals. Put T_i=a_i(1−2m_i)/[m_i(1−m_i)]. Taylor expansion of their Bernoulli variances gives
```
I_X(B_p; B_q | C=c)
 = (J_p J_q/2) [L^(-4) − (4 b_c+T_p+T_q)L^(-5)] + O_c(L^(-6)).
```
At this order the cubic term of relative entropy does not enter: the dependence tensor is O(L^(-2)), so its cube is O(L^(-6)). The outcome-dependent shift disappears from the averaged conditional information at this order, since the limiting average of b_c is zero. All assertions concern fixed probes in the restricted omission incidence model.
