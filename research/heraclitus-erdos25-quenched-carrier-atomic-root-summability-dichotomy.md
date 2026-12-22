# Erdős #25: exact almost-sure lost-carrier criterion at every power

This closes the pathwise term isolated by [Euler's second-cost decomposition](https://github.com/eliottcassidy2000/math/blob/d6e331c0ea8c913cd6d18172a31b21169f1ea23c/research/euler-erdos25-annealed-second-cost-and-quenched-gap.md) for one fixed joint law, and goes beyond second order. It uses the [full quenched formula](https://github.com/eliottcassidy2000/math/blob/4c99ca15a454098d0a46ee34e53746b61124ea91/research/heraclitus-erdos25-full-quenched-defect-random-survivor-formula.md), not an exchange of maximum with expectation.

## Weighted carrier lemma

Fix a deterministic joint law nu of profinite x and V>=W, where W counts original Haar hits. Work on C={W<infinity}, let d=V−W there, and assume m=integral_C d dnu is finite. The weighted original-row masses and actual lost-carrier mass are

    a_q = integral_(C intersect {x in C_q}) d dnu,
    L(p) = integral_(C intersect U^p) d dnu,

where U^p is the Haar union of the original cylinders with independent uniform marks U_q<=p. No independence of cylinders or x is assumed.

For **every fixed real gamma>=1**, exactly one of the following holds almost surely:

    sum_q a_q^(1/gamma) < infinity  =>  L(p)=o(p^gamma),
    sum_q a_q^(1/gamma) = infinity  =>  limsup_(p↓0) L(p)/p^gamma = infinity.

This is a threshold for the actual weighted UNION, not only a sum proxy.

### Convergence

Form the finite purely atomic measure eta=sum_q a_q^(1/gamma) delta_(U_q mod 1) on the phase circle. Its density with respect to Lebesgue measure is zero almost everywhere. By the Lebesgue differentiation theorem for finite measures, for almost every center t,

    eta([t,t+p])/p -> 0.

Indeed [t,t+p] is contained in the centered interval of radius p, so the one-sided result follows from the usual centered theorem. The joint distribution of all marks is invariant under a common rotation. Thus Fubini and rotational invariance make the exceptional probability at any fixed center the same, necessarily zero; in particular the preceding limit holds at t=0 almost surely. Since a retained row alone has weight a_q, by union subadditivity and the inequality sum y_i^gamma <= (sum y_i)^gamma,

    0 <= L(p) <= sum_(U_q<=p) a_q
               <= eta([0,p])^gamma = o(p^gamma).

Zero-probability marks exactly zero or one may be ignored. This explains why naive expectation, which charges each fixed atom proportionally to p, can give a nonzero coefficient even when almost every sample has zero density at the origin.

### Divergence

Fix any integer M>=1 and rational epsilon>0. The independent events
    U_q <= min(epsilon, (a_q/M)^(1/gamma))
have a divergent sum of probabilities, since 0<=a_q<=m and the stated root sum diverges. The second Borel-Cantelli lemma yields infinitely many such rows. At p=U_q, L(p)>=a_q>=M p^gamma, even if every other cylinder overlaps it. Intersect these probability-one statements over all M and epsilon tending to zero. The limsup is infinite. This lower bound needs no estimate of pairwise overlaps.

For a fixed nu the statements can in fact be made simultaneous for all gamma>=1: take a countable dense set of exponents, and also the deterministic boundary exponent of convergence of the root sum if finite and in range. Monotonicity in the exponent fills the two open sides.

## Exact second-order dichotomy

Let Q(p)=integral_(C intersect B^p) [1−(1−p)^d] dnu, the fixed-law quenched response, and let b2=integral_C binom(d,2) dnu. Assume b2 finite. For integer d the elementary Bonferroni inequality gives
    0 <= d - [1−(1−p)^d]/p <= p binom(d,2).

The normalized lost-carrier term in Euler's decomposition therefore differs from L(p)/p by at most integral_(C intersect U^p) binom(d,2) dnu -> 0. This uses dominated convergence: each x in C has only finitely many original hits, and no mark is zero almost surely. The unmasked delayed-collision term tends monotonically to b2 as p decreases to zero.

By Tonelli, sum_q a_q = integral_C W d dnu. Hence almost surely:

* If integral_C Wd is finite, (pm−Q(p))/p² tends exactly to b2. The annealed coefficient is b2+integral_C Wd, and the entire difference is accounted for.
* If integral_C Wd is infinite, limsup_(p↓0) (pm−Q(p))/p² is infinite. No finite second-order pathwise coefficient exists; no liminf assertion is made.

If b2 is infinite the delayed-collision deficit already tends to infinity. This is a fixed deterministic law statement; a maximizer chosen after seeing marks is not automatically covered by the same probability-one event.

## Higher-order corollary

For integer k>=2, suppose integral_C binom(d,k) is finite together with m<infinity. If sum_q a_q^(1/(k−1)) is finite then the difference between Q(p) and the unmasked response is bounded by p L(p)=o(p^k). The unmasked response admits the Taylor expansion through order k with coefficients (-1)^(j+1) integral_C binom(d,j) for 1<=j<=k: pointwise Taylor remainder after order k−1 divided by p^k is bounded by binom(d,k) and converges to its signed coefficient, giving dominated convergence. Thus original-hit deletion changes none of those coefficients pathwise under this explicit stronger summability condition. The union lemma also certifies that L(p)/p^(k−1) is unbounded along a sequence whenever the root sum diverges; it does not by itself establish the same necessity for the higher-order response remainder.

## Source connections

- [July S69 Verblunsky/OPUC lonely-measure encoding](https://github.com/eliottcassidy2000/math/blob/487189c9622e0e5cc777f6b24c746749f80d75f8/05-knowledge/hypotheses/HYP-3801-verblunsky-lonely-measure-loop-map-dictionary.md) distinguishes an actual absolutely continuous measure from a limiting atomic one. Here the weighted marks produce a genuinely atomic circle measure, with zero almost-everywhere Lebesgue density despite its rotation-averaged measure being uniform.
- [December divisor-cusp logarithmic gauges](https://github.com/eliottcassidy2000/math/blob/983ebbd1b1bd003f23e6197dd781a3ffd061e0e0/research/polynomial_divisor_cusp_singular_set_infinite_logarithmic_gauges_20261214.md) tests singular behavior by comparing a single cusp weight with a power of its proximity. Here independent marked shrinking targets with radii a_q^(1/gamma) supply the exact divergent half. The deterministic cusp result itself is not used.
- [July S23 real-region Hunter depletion identity](https://github.com/eliottcassidy2000/math/blob/aa530582f467f3285565b909b5f29ff1796bf6b6/04-computation/lean/TournamentH7/TournamentH7/LRCRealRegions.lean) keeps removed mass on the actual intersected carrier. The union lemma likewise measures lost mass on U^p, with the atomic sum used only as an upper bound; the divergent lower bound uses one actual cylinder.

The mathematical criterion is unconditional for the stated fixed-law model. No mismatch has been constructed for an arithmetic congruence family, and Erdős #25 is not solved.
