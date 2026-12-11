# One prime quota stays broad while the opposite quota turns half-Gaussian

In the [broad mixed model](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md), actual base-2 failures F and opposite eligible marks R compete at each address. At beta=1 neither the joint broad profile nor the single-base critical point beta=1/2 describes the two quotas: **only the eligible mark becomes critical**, and the two budgets move to different scales.

Let L=log z, beta=1+c/sqrt(L) for c in a fixed compact set, and alpha=beta/L. Weight both marks by w_l=log(l)/l^alpha, and require both sums to exceed the exact target u=sum_(3<=l<=z) w_l. In the independent model the two states have disjoint probabilities rho_F=1/[l(l-1)] and rho_R=1/(l-1). Put

    A=(2/pi)^2,    J(c)=integral_0^infty exp(-c y-y²/2) dy.

Then

    log Prob[F>=u,R>=u]
        = -3z + (z/L)[(1/2) log L + log J(c) + 2 log(pi/2) + o(1)].

The hard-conditioned F-budget on x=l/z has limiting density A/(A+x²) dx when divided by u. The R-budget on y=log(l/z)/sqrt(L), divided by u, has density exp(-c y-y²/2) dy/J(c) for y>=0. In particular the two marks are not competing on the scale carrying most of either budget, even though they are mutually exclusive at every prime. The theorem also holds on actual primes p=5 mod 8 in [X,2X] whenever z^b=o(log log X) for a fixed b>2. It does not assert a microscopic local limit in this hybrid window.

## Mixed saddle with two normalizations

Write the two tilts as

    t_F=2 exp(beta)+exp(beta) k_F/L,
    t_R=exp(beta)+exp(beta) [- (1/2) log L + k_R]/L.

On compact x=l/z bands the F odds converge to exp(k_F)x^-2, whereas the R odds vanish. The F mean divided by z exp(-beta) tends to the integral of exp(k_F)/(x²+exp(k_F)). Thus k_F -> log A at the target. The integral keeps the broad subcritical-looking x-coordinate even though the other type has moved out of that chart.

For y=log(l/z)/sqrt(L)>0 on compact subintervals, the R odds are

    L^-1/2 exp(k_R) · exp[-y sqrt(L)-c y-y²/2+o(1)].

This follows by expanding (t_R exp(-beta j)-1) j L at j=1+y/sqrt(L). Meanwhile the F odds are exponentially small there. Differentiating l=z exp(y sqrt(L)) supplies a factor sqrt(L) exp(y sqrt(L)) in the budget integral, so the R mean divided by z exp(-beta) tends to exp(k_R) J(c). This fixes k_R -> -log J(c).

Here are the tail controls behind these limits. The F-weight beyond large compact x intervals is uniformly summable from its exponent 2 beta>1, using the same x localization as the single broad saddle. For R above z with j-1 small, the normalized exponent is bounded by C|y|-c_0 y²: the first derivative of j exp[-beta(j-1)] at 1 is -c/sqrt(L), and its second derivative stays negative in that neighborhood. The log-L prefactor differs from L^-1/2 by at most exp(O(y log L/sqrt(L))), which is also absorbed by the Gaussian bound. For j>=1+epsilon the exponent stays below one by a uniform gap on any fixed compact j-range. Beyond large fixed j, t_R w_l<=epsilon' L and elementary l^(-1-alpha) sums control the far moment and derivative tails. Below z, the R occupancy vanishes on fixed x-bands; the weight of x near zero is bounded just by the prime count. The same bounds work for the mean, the log moment, and the scaled first two derivatives. They are uniform for bounded k_F,k_R,c.

Thus the limiting target-mean map is separated and has positive diagonal derivative at its solution. Minimizing the normalized convex log moment minus the target linear functional in a small ball around that solution gives the exact finite-z saddle, with the two k parameters as above. No assumption of exact finite-z independence is used.

## Entropy and hard conditioning

The F part of the log moment contributes (z/L)(2+o(1)), by integration by parts in the broad x-profile: the integral of log(1+A x^-2) is twice its occupancy integral. The R part contributes (z/L)(1+o(1)), because its active states are sparse above z and have weight asymptotic to L exp(-beta). Its log-moment contribution below z is negligible: on fixed x-bands the odds vanish, and the very small x part is bounded by the integrable O(1+|log x|) estimate. The competing-state correction to the sum of the two log moments is o(z/L). For the local positive increments a_l,b_l, the difference between log(1+a_l+b_l) and the sum of individual logs is bounded in magnitude by their smaller log; F's log mass is tight on compact x-bands where R's contribution tends to zero.

Since u=z exp(-beta)(1+beta/L+o(1/L)), subtracting (t_F+t_R)u cancels the log moment's 3z/L term up to o(z/L). It leaves (1/2)log L + log J(c) - log A as stated. At the exact tilt, covariance divided by z L exp(-2 beta) tends to diag(1/2,1): the F occupancy derivative gives integral p_F(1-p_F)=1/2, R is sparse, and their product is negligible because the carrying regions separate. These derivative limits at perturbed tilts give a bivariate Gaussian normal window. Undoing the tilt in its bounded positive quadrant costs exp(-O(sqrt(zL))), negligible versus z/L. Compact profile deviations cost exp(-Omega(z/L)) under the tilt by bounded-score concentration, so the result persists under the hard event.

For actual primes, use the [mixed typed-divisor transfer](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md), which applies uniformly to this moving beta. The largest limiting tilt is 2e and the score sup is at most (2+o(1))L. Rankin with exponent alpha/2 therefore has product log O(z^mu L²) for any mu>2, beaten by the log-power cutoff if b>mu. For large combined moduli charge the larger of the two shore divisors and bound the other exponential deterministically as in that transfer. The relative moment comparison holds with the normal-window tilt perturbations and fixed mark-count fields on the active x- or y-bands; all those coefficients stay positive since their occupied scores grow like L. It transfers the normal window and the profile concentration. This argument still says nothing about the Artin empty fibre.

Replay: 1,440,000 log-coordinate quadrature terms across twelve (L,c) pairs. At L=4,096 and c=0, the separated normalized means were 0.99371 and 1.00181, with mixed product-mass 0.00614 and normalized log moment 3.00208.
