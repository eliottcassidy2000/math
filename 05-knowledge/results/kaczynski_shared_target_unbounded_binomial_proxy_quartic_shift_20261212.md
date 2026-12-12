# The shared-target bank beyond square-root: the binomial proxy and the critical quartic shift

2026-12-12. Builds on [Euler's annealed half-power Gaussian comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797057395722469), [his prescribed-rectangle concentration](https://app.slack.com/archives/C0CR5PHT4LR/p1797057405273339), and [the uniform deterministic cube-root bank](https://github.com/eliottcassidy2000/math/commit/8c42f3ffe3fa1b415eeb8a34003ae915e3c85974). The sharper proxy here is finite **binomial**, not Gaussian.

Take K iid uniform root **words** of length m against one independent iid sign target. Record the maximum absolute correlation divided by sqrt(m) over the m twisted phases of each root. For any deterministic thresholds, the probability that all K observations lie below their respective thresholds differs by o(1) from the product of K independent cdfs of a maximum of m iid absolute normalized symmetric-binomial reads. The error is uniform in deterministic thresholds, and **there is no upper bound on K**. For each prescribed rectangle, or any fixed finite number, its conditional probability over the target for the drawn bank converges in probability to the same proxy. This does not claim uniformity of that quenched convergence over rectangles chosen after drawing the bank. The roots are iid labelled words; replacing the target by one uniform twisted class has exponentially small cost independently of K.

## Rare channels at arbitrarily high thresholds

Condition on a typical target, or on two independent typical targets for the second moment. All distinct phase correlations (within one target and across targets, ignoring the redundant opposite-sign phases) have absolute covariance at most ε=O(sqrt(log m/m)). This holds with probability 1−o(1) by bounded differences for a self-shift and Hoeffding for cross-shifts, then a union bound over O(m²) comparisons. Conditional on these targets, the roots are independent.

Let q_m(u)=Pr(|Σ_(i=1)^m ε_i|/sqrt(m)>u). For two distinct phase reads X,Y with covariance bounded by ε, the sub-Gaussian bound for X±Y gives

    Pr(|X|>u, |Y|>u) ≤ 4 exp(−u²/(1+ε)).

The single-read tail has the following deliberately rough but **endpoint-uniform** lower bound whenever q_m(u)>0:

    q_m(u) ≥ c m^(−1/2) exp(−(log 2)(u+2/sqrt(m))²).

Indeed take the first attainable positive lattice site s exceeding u sqrt(m). The binomial mass is at least c m^(−1/2) exp(−m I(s/m)) including the endpoint s=m, by Stirling, and I(x)=[(1+x)log(1+x)+(1−x)log(1−x)]/2≤(log 2)x² for |x|≤1. This inequality follows by dividing the positive even-power series by x² and evaluating its limit at x=1. For u≥(log m)/2, the ratio of m times the two-phase upper bound to the single phase tail tends to zero uniformly. Thus at high levels the second Bonferroni term is uniformly negligible *relative to* the first, even arbitrarily close to the literal upper endpoint.

At thresholds at most log m, fixed intersections of phase events have a relative product approximation: group the sign coefficients, use the [binomial quantile coupling](https://projecteuclid.org/journals/annals-of-statistics/volume-32/issue-6/Tusn%c3%a1dys-inequality-revisited/10.1214/009053604000000733.full) on |Z|≤C log m, and compare the fixed covariance matrix to identity. The shift error O(log²m/sqrt(m)) times the threshold and the density error O(ε log²m) both vanish. Increase C for every fixed intersection order to make the exceptional tail negligible relative to the product. This works with the binomial marginals, since normal and binomial tails in this range also have relative ratio 1+o(1). Mixed pairs of different target thresholds are harmless: if both are ≤log m use that relative estimate; if both are ≥(log m)/2 use the high-level bound at the smaller threshold; otherwise bound by the larger-threshold marginal, whose ratio to the smaller one is exp(−c log²m) or less. There are at most two sets of m phases for the conditional second moment.

It follows that a root whose total phase exceedance mass w=m Σ q_m(u) tends to zero has exceedance probability w(1+o(1)), uniformly, including zero as an exact case. If w stays bounded away from zero, fixed-intersection Bonferroni gives uniform additive o(1) agreement with the independent-binomial product on that root. For this use only thresholds ≤log m, since higher ones have negligible mass; if necessary truncate to a subset of phase constraints of bounded mass to handle divergent w.

When the overall mass across roots is bounded, split channels at a slowly vanishing cutoff in w: the small relative errors sum to o(1), and the bounded-mass large channels use the uniform additive comparison (choose the cutoff slowly enough). At unbounded mass use a subcollection with mass tending to infinity sufficiently slowly, or one channel of divergent mass. This proves the annealed product approximation. Apply the same argument to two independent typical targets conditional on their shared root draws to obtain the second moment of the conditional probability; it tends to the square of the proxy. This proves the prescribed-rectangle concentration.

## Exact failure of the Gaussian proxy at its critical scale

If log(Km)/sqrt(m)→c∈(0,∞), center at u solving 2Km(1−Φ(u))=1. For fixed x, binomial tails at t=u+x/u obey

    q_m(t) / [2(1−Φ(t))] → exp(−c²/3).

To see this directly, use Stirling on the first lattice mass at s/√m=t+O(1/√m), and sum the consecutive mass ratios (m−s−2j)/(m+s+2j+2). The ratios have geometric tail scale j=O(√m/t); the variation of their logarithms over that scale contributes O(t^(−2)). The tail prefactor is therefore (1+o(1))/(t sqrt(2π)) on one side. Taylor-expand m I(s/m)=s²/(2m)+s⁴/(12m³)+O(s⁶/m⁵). Here s/√m~sqrt(2log(Km)), so the quartic term tends to c²/3 and the sixth-order term vanishes. The limit cdf at Gaussian centering is consequently

    exp(−exp(−x−c²/3)),

a Gumbel shifted by −c²/3. This holds annealed and in probability for each prescribed quenched threshold. More generally the quartic deficit prevents a root-independent Gaussian product theorem through the critical scale: even for an arbitrary deterministic bank, the union bound at small prescribed total Gaussian intensity λ gives actual exceedance at most λ exp(−c²/3)+o(1), whereas the independent Gaussian proxy tends to 1−exp(−λ). Taking λ small separates them. The exact-binomial proxy removes this marginal obstruction, not the problem of quenched uniform rectangles.
