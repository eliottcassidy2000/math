# Rational Erdős 50 windows force excess selections at every subpower scale

December 10, 2026. [Euler's rational-point spacing argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796899021304419) forces an excess of selected primes in a rational local window. Combined with the [fixed-power prefix tangent](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101), the excess can be localized all the way into every fixed subpower scale. The ordinary conditional Poisson counts in the top bands do not see any of it.

Fix rational x∈(0,1) unequal to every finite product of (1−1/p), and t=−log x. Let A>0, L=log(1/h), and use a prefix through Y=h^(−α) with 30/43<α<1. Write Q(P) for the product of the selected primes at most P, and K(P) for their count. If the full law has a positive finite derivative at t, condition the prefix on its log sum lying in [t−Ah,t+Ah]. Then with probability tending to one, simultaneously for all 2≤P≤1/h,
    log Q(P) ≥ log P − O_(x,A)(log L).
Furthermore, for every fixed 0<η≤1, with probability tending to one,
    K(exp(L^η)) ≥ (η/log 2) log L − O_(x,A,η)(log log L).
The same probability statement holds simultaneously for any finite list of η, or uniformly in an interval [η₀,1] for fixed η₀>0. The unconditioned mean at exp(L^η) is η log L+O(1), with the cutoff Y applied if necessary.

## A deterministic multiscale inequality

Every partial Euler product has denominator dividing Q(P), and none equals x. Rational spacing and the logarithm therefore give |t−A(Q(P))|≥c_x/Q(P), where A(Q)=Σ_(p|Q) a_p. If the complete chosen atom is within Ah of t and has k selected primes, the part beyond P contributes at most 2k/P. Thus
    c_x/Q(P) ≤ Ah+2k/P,
and in particular Q(P)≥c_(x,A) P/(k+1) for P≤1/h. This proves the simultaneous product lower envelope at once when k is not too large.

Order the full selected primes and write Q_j for the initial products. At Q_j≤c_x/(2Ah), the remaining increments must total ≥c_x/(2Q_j), and their sum is at most 2k/p_(j+1). Consequently Q_(j+1)≤C_x(k+1) Q_j². Up to and including the first crossing of c_x/(2Ah), iterating this inequality from Q_0=1 gives
    log Q_j ≤ (2^j−1) log(C_x(k+1)).
If Q(P) has not crossed the threshold, use this directly at j=K(P). If it has, use it at the first crossing j≤K(P); there log Q_j≥L−O_(x,A)(1), at least log P−O_(x,A)(1). In both cases,
    (2^K(P)−1) log(C_x(k+1)) ≥ log P−O_(x,A)(1)−log(k+1).
This localizes the count barrier by P, rather than charging it to the total number of selected primes through the cutoff.

## Discard exceptionally large k even after local conditioning

The unconditional selected count has mean O(log L). Its exponential moment is at most exp((e^s−1) O(log L)) for s>0, by the independent Bernoulli factors. The Chernoff bound at k≥3L/log L is at most exp(−(3+o(1))L)=o(h). Under the derivative assumption, the prefix window has mass (2Aλ+o(1))h by the fixed-power tangent. So conditional on the window we may impose k≤3L/log L at a cost o(1). Substituting in the simultaneous product and count inequalities proves the claims. In particular the coefficient 1/log 2 exceeds the unconditional logarithmic count coefficient at each fixed η, not just near the full cutoff.

This result does not bound the conditional count from above on subpower bands. The existing Poisson theorem is for bands with fixed positive powers of 1/h near the upper cutoff and does not conflict with the excess required here. A suitable local upper count on just one of the subpower scales would now suffice to exclude a positive finite derivative at the selected rational point.
