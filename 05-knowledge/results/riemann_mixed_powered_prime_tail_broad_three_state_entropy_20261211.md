# The broad competing-prime interface has a three-state entropy constant

The [merged narrow interface](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md) describes real base-2 failures F at p-1 competing with eligible marks R at p+1. The [broad one-mark moving-exponent law](https://app.slack.com/archives/C0CR5PHT4LR/p1797020312155969) instead stretches the interface to the scale of the cutoff itself. Here the two broad fronts are resolved jointly. Their entropy is not the sum of the two single-front entropies.

Fix beta>1, let L=log z, alpha=beta/L, and use weight w_l=log(l)/l^alpha. Require both F and R to exceed the same exact target u=sum_(3<=l<=z) w_l. In the independent model of the [mixed tail](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md), each odd prime has mutually exclusive probabilities 1/[l(l-1)] for F, 1/(l-1) for R, and the complement. Define A,B>0 by

    integral_0^infty A/(x^(2beta)+B x^beta+A) dx = 1,
    integral_0^infty B x^beta/(x^(2beta)+B x^beta+A) dx = 1.

Then the hard-tail log probability is

    log Prob[F>=u,R>=u] = -3z - log(A B) z/L + o(z/L).

At l=xz, the hard-conditioned empirical F/R profile is precisely the two displayed integrands, with a third state being their complement. More precisely, counting each marked prime with mass L/z gives the indicated density on compact x-bands in (0,infinity), in conditional probability. The same theorem holds for actual p=5 mod 8 in [X,2X] if z^b=o(log log X) for any fixed b>2 exp(beta)/(e beta).

## One scalar determines the two normalization constants

Set x=A^(1/(2beta))y and k=B/sqrt(A). Let J_0(k),J_1(k) be the integrals in y of 1/(1+k y^beta+y^(2beta)) and k y^beta/(1+k y^beta+y^(2beta)). The function J_1 is strictly increasing, J_0 strictly decreasing; at k=0 J_1=0, and as k tends to infinity J_0 tends to zero while J_1 is bounded below on a fixed compact interval. Thus J_0=J_1 has a unique solution. Then A^(1/(2beta))=1/J_0 and B=k sqrt(A).

At **beta=2**, inversion y->1/y gives J_1=k J_0. Hence k=1 and the quartic integral is J_0=pi/(2sqrt(3)). Writing c=2sqrt(3)/pi, this gives (A,B)=(c^4,c^2) and the entropy correction is **-6 log(c) z/L**. For the integral, add the integrand to its inverted copy and substitute t=y-1/y; the resulting integral is half the Cauchy integral with denominator t²+3. At k=2 the beta integral gives J_1/J_0=2/(beta-1), so the scalar root crosses 2 exactly at beta=3. This distinguishes two root shapes of the denominator, not two different hard-event phases.

## Saddle, budget, and entropy

Use t_F=2 exp(beta)+exp(beta) k_F/L and t_R=exp(beta)+exp(beta) k_R/L. At l=xz the two tilted odds against the empty state converge to exp(k_F) x^(-2beta) and exp(k_R) x^(-beta). The prime number theorem gives intensity z/L in the x-coordinate. With k_F=log A and k_R=log B, both means divided by exp(-beta)z tend to one. The convergence and its first derivatives are uniform for k in compact sets. On x→0 use the occupancy cap and the integrable log growth of the log moment. On x→infinity near j=log(l)/L=1, the odds are bounded by a constant times x^(-beta+epsilon), integrable since beta>1. On bands j>=1+epsilon the weighted mass exponent j(1-r+r exp(-beta(j-1))) is below 1 for r=1,2: its derivative is negative there. Beyond a large fixed j, the maximal score is o_J(1)L, so direct summation of log(l)^d/l^(1+alpha) controls the remote contribution to the moment and to its first two derivatives. These estimates justify differentiating and give the scaled categorical covariance integral, which is positive definite.

The exact finite-z saddle m=(u,u) exists with k=(log A,log B)+o(1). One can minimize the normalized convex log moment minus its target linear form in a small ball around the limiting k: its gradients converge uniformly, and the limiting Hessian is positive definite, so the minimum is interior. The log moment at the saddle is z/L times the integral of log(1+B x^(-beta)+A x^(-2beta)). Integration by parts gives beta times twice the F-mass plus the R-mass, hence 3 beta. Meanwhile the prime number theorem gives u=exp(-beta)z(1+beta/L+o(1/L)). Subtracting t·(u,u) cancels 3 beta and leaves the claimed correction. Under the exact tilt, the covariance is of order zL with positive definite limit after that normalization; Taylor expansion of the log moment on perturbations O(1/sqrt(zL)) gives a two-dimensional normal window. Undoing the tilt on the positive quadrant of that window costs exp(-O(sqrt(zL))), negligible on the z/L scale. Fixed fractional deviations of the empirical profile cost exp(-Omega(z/L)) under the tilt by independent bounded-variable concentration, so the same profile holds under hard conditioning.

## Actual primes: keep the two divisor shores

Use the mixed small Kummer intersection estimate from the [opposite-carrier tail proof](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md). Expand in typed divisors d_F|p-1, d_R|p+1; they are coprime. For medium combined modulus use the unique sign progression and Brun–Titchmarsh. For large combined modulus d>X^(1/3), one shore exceeds X^(1/6). Charge that shore using its single-progression incidence O(log X/d_i), and bound the full other tilted moment deterministically: splitting at sqrt(log X) gives log bound O(sqrt(log X) log log X + log X/(sqrt(log X))^alpha)=o(log X/L). This is smaller than the large-divisor Rankin saving.

For the middle range take Rankin exponent alpha/2 as in [the sharpened moving-exponent transfer](https://github.com/eliottcassidy2000/math/commit/327ca77dbd9376246abe239cd31d16db9a493458). The log of the Rankin product is O(z^mu L²) for any fixed mu>2 exp(beta)/(e beta): the maximal occupied score near the saddle is at most mu L, and sum_n log(n)/n^(1+alpha/2)=O(L²). Thus the log-power cutoff beats it for the stated b. The same domination controls omitted model terms and finite exponential perturbations of counts in compact x-bands, where the main scores remain positive. This gives relative arithmetic/model moments at the exact tilts, their normal-window perturbations, and the profile-count perturbations. The normal-window and hard-event arguments above transfer without a new saddle. No empty-fibre Artin conclusion follows.

Replay: 9,450,000 quadrature evaluations through six beta values checked the scalar balance and the entropy coefficient; at beta=2 the correction coefficient is about -0.58634062.
