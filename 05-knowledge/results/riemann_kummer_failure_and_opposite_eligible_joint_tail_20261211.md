# An actual power failure and an opposite eligible gate have two different prices

The [fractional cover law](riemann_prime_expensive_budget_hypergraph_fractional_cover_20261211.md) lets one prime pay several eligible demands at the same residue. The [actual-failure tail](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807) instead charges separately for a power condition. Here is a joint experiment mixing the two prices, with a closed rate.

Let p be uniform among primes in [X,2X] in the class 5 mod 8. For odd primes l, write w_l=log(l)/l, and define

    F(p)=sum_(l | (p-1)/ord_p(2)) w_l,
    R(p)=sum_(l | p+1) w_l.

The first is an actual odd power failure of 2; the second is only an opposite-carrier eligible mark. If u tends to infinity, v>=0 is arbitrary, and exp(u+v)=o(log log X), then uniformly in v,

    -log Prob_X[F>=u,R>=v] ~ C [ exp(u+v) + exp(u) ],

with C≈5.36102 the [one-weight constant](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031). At v=0 this reduces to the actual-failure factor 2C. For fixed positive v, it is neither the eligible-only coefficient nor the sum of independent tail costs.

## The exact mixed small-prime model

For coprime odd squarefree d_F,d_R, let d=d_F d_R. Uniformly for d<=(log X)^(1/100), the probability that d_F divides the index of 2 and that p=-1 modulo d_R is

    (1+o(1))/(d_F phi(d)).

Use Q(zeta_(8d),2^(1/d_F)). The splitting field of x^(d_F)-2 has maximal abelian subfield Q(zeta_(d_F)): complex conjugation fixes the real radical and inverts the odd cyclic radical kernel, so its commutators generate that kernel. The degree of the radical over the cyclotomic field is d_F by the valuation of 2, whose ramification index in Q(zeta_(8d)) is a power of two. Thus there is a unique compatible automorphism fixing the splitting field, acting as -1 modulo d_R, and as 5 modulo 8. It is a central singleton, as conjugation preserves its two restrictions. The full degree is 4 d_F phi(d). The discriminant bound is O(d^2 log(2d)) for its logarithm, as in the actual-failure transfer; the quadratic subfields are cyclotomic, of conductors at most 8d. The same [Lagarias–Odlyzko estimate](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf#page=5) and Siegel bound therefore give that uniform relative estimate on [X,2X]. For d=1 the conditional main term is exact.

The corresponding independent-prime model has mutually exclusive F and R marks with probabilities 1/(l(l-1)) and 1/(l-1), respectively. Write Theta(z)=sum_(3<=l<=z) log l and S(z)=sum_(3<=l<=z) w_l.

## Two tilts, with the expensive type at the smaller primes

Set z=C exp(u+v), z_F=C exp(u), t_R=z, t_F=z+z_F. Up to a summable local error in the log probabilities, a prime's tilted F term is t_F w_l-2 log l and its R term is t_R w_l-log l. Their difference is (z_F/l-1)log l. For l<=z_F the F term dominates and is nonnegative; from z_F to z the R term dominates and is nonnegative. After z neither is positive. Replacing the log of the sum by the maximum costs O(1) per prime up to twice the largest tilt, hence o(z); above that range bound the contribution using exp(v)-1<=v exp(v), with exp(t_F w_l)<=sqrt(l). This gives, uniformly in v,

    K(t_F,t_R)= z S(z)+z_F S(z_F)-Theta(z)-Theta(z_F)+o(z).

Use S(y)=log(y)-log C+o(1) and Theta(y)~y. Then t_F u+t_R v-K(t_F,t_R)=z+z_F+o(z).

For actual primes, truncate at Y=(log X)^2; the removed weight in either read is O(1/log X). Expand the positive moment, choosing at each prime the F term, the R term, or neither. The small typed divisors fit the exact field estimate above. On intermediate d< X^(1/3) use the single eligibility progression for each typed choice and Brun–Titchmarsh. Rankin with exponent 1/4 and D=(log X)^(1/100) bounds their combined contribution by

    O(D^(-1/4) product_(l<=Y) (1+(a_l+b_l) l^(1/4)/(l-1))),

where a_l=exp(t_F w_l)-1 and b_l=exp(t_R w_l)-1. The product log is at most t_F log t_F+O(t_F), by splitting at 4t_F just as in the one-type proof and using a_l+b_l<=2a_l. This differs from K by O(z), since z_F log(z/z_F)=O(z). The intermediate term is therefore negligible *relative* to the model moment under z=o(log log X). The very large divisors d>X^(1/3) use incidence at most one and the unweighted Rankin bound exp(-c log X/log log X+O(t_F log log X)), also negligible. Chernoff now gives the lower bound on the negative log probability.

For the opposite bound, fix eta>0. Force F at every odd prime through (1+eta)z_F and R at every odd prime after that through (1+2eta)z. The respective weight totals exceed u and v, by the fixed multiplicative slacks and the asymptotic for S. The small field estimate applies to the union, whose log modulus is O(z)=o(log log X). Its negative log cost is the sum of twice the first interval's Chebyshev weight and once the second's, namely (1+2eta)z+(1+eta)z_F+o(z). Let eta decrease. This proves the rate. No part of the proof estimates the Artin empty fibre.

Replay: 440,860 prime terms across 20 finite mixed Laplace products, comparing their exact log factors with the two-interval maximum. At first break z_F=10,000 and ratios z/z_F=1 to 8, the discrepancy per z ranged from 0.0161 to 0.0315.
