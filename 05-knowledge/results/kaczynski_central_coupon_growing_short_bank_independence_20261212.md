# A growing short-period bank decouples at the central coupon crossover

2026-12-12. Extends [Euler's finite short-bank independence](https://app.slack.com/archives/C0CR5PHT4LR/p1797059149735869) and [Gauss's short halos](https://github.com/eliottcassidy2000/math/commit/d1b342478e901a57dcbd539e78be7276d98fc519). The bulk here means **all internally generic full orbits**, not a randomly packed subfamily. We use [Euler's generic bulk theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797059130184659) for its fixed-tuple bounds; internally nongeneric orbits outside the indicated halos remain outside the claim.

Assume v=V_r/2^m∼κ/m², κ>0. Let D=floor((1/10)sqrt(log m)), and retain all admissible half-periods d≤D. Call a full orbit internally generic if distinct non-antipodal phase signs have correlation at most log m/sqrt(m) in magnitude (an absolute constant multiple is harmless). At fixed bank size (log N_m+x)/(2m v), the probability of covering all internally generic full orbits and all these short orbits is

    (1+o(1)) exp(−e^(−x)) ∏_(d|m, m/d odd, d≤D) (1−2^(−d))^N_d.

The same formula holds if in addition every class within h=o(sqrt(m)/log m) of a retained short orbit must be covered. In a Poissonized bank replace the Gumbel factor by E exp(−exp(−x−Z)), with Z normal of variance 2κ log 2. The divisor product is unchanged.

## Conditioning on fixed generic bulk misses

There are O(2^D) short physical centers. Their minimum distance is at least m/D by the period grid. The quantitative overlap bound 2λ^j, with −log λ=(2+o(1))log m/m here, shows that the *total sampled intensity* of sites shared by distinct short balls is at most

    exp(2D log 2 − (2+o(1))log m/D) = exp(−Ω(sqrt(log m))).

This is negligible relative to the short coverage product, whose negative log is O(log(D+2)) by the reciprocal divisor sum. Remove shared sites and add independent filler to recover the original marginal masses, at this negligible error.

Now condition on a fixed tuple of generic bulk orbits all being missed, so that the bank samples are iid outside their neighborhood union. Apart from a negligible set of tuples, every bulk phase has correlation O(log m/sqrt(m)) with every short center. The count of exceptions among tuples with all mutually generic bulk phases is bounded by a union over O(t m 2^D) comparisons and Hoeffding, giving exp(−Ω(log²m)) in relative frequency. Their joint miss probabilities still have the generic order N_m^(−t). The internally generic tuples with nongeneric cross overlaps can be discarded with the same relative error needed here: the bulk proof bounds their weighted factorial contribution by exp(−Ω(log²m)) in the weakly correlated tail, exp(−Ω(sqrt(m log m))) for the very close clusters, and exp(−Ω(m)) for fixed moderate correlation. In particular these errors are smaller than the vanishing short product.

For the retained tuples the relative two-cap estimate makes loss from any one short ball O_t(mv²). Across all short balls this costs sampled intensity O_t(2^D/m)=o(1), and in fact polynomially small. Renormalizing the sampling law to the complement of the bulk union, of mass 1−O_t(1/m), has the same error. The short cells can now be Poissonized even inside this fixed-size bank: their total per-sample mass is O(2^D v), so the total variation comparison of their multinomial occupancy with independent Poissons costs O(bank_size·(2^D v)²). This also follows by coupling the total rare-cell count to a Poisson and using the same conditional allocation given the count. Each short orbit's total intensity is then d(log N_m+x)/m = d log 2 + O(d log m/m); summed over all short centers the change to the exact intensity is still polynomially small. Consequently the conditional short coverage probability is the same product to relative error, uniformly over retained generic tuples.

Using this conditional product in the fixed factorial moments of the bulk miss count gives Poisson(e^(−x)) even conditioned on the short coverage. To absorb the halos, compare short coverage at radii r and r−h, using the same conditional argument. The latter guarantees the halo by a triangle inequality with one witnessed alignment. The binomial tail ratio shifts the short intensities by a factor 1+O(h sqrt(log m/m)) uniformly; its log-product cost is O(D h sqrt(log m/m))=o(1), since N_d 2^(−d)≤1/(2d). Thus both sandwich endpoints have the same relative product.

For the Poisson bank condition on its sample count. On bounded x perturbations the fixed-bank result is uniform by monotonicity and continuity. The bank-count fluctuation in x has the stated normal limit. To justify averaging *relative* to the short factor even if it vanishes, restrict first to count perturbations |x|≤log m: the short-only probability is uniformly bounded by (1+o(1)) times the same divisor product there, by the intensity calculation above, and the probability outside that range is superpolynomially small. Then let the bounded Gaussian window increase.

## An explicit diverging example

For odd primorials with largest prime y, D≈sqrt(log m)/10 is eventually smaller than y. The short-period divisors in this truncation are exactly all odd squarefree d≤D. Thus the short product is C D^(−2/π²)(1+o(1)) for a finite positive C. Indeed N_d log(1−2^(−d))=−1/(2d)+an absolutely summable correction. Möbius inversion of the odd squarefree harmonic sum gives (4/π²)log D plus a convergent constant, using the odd harmonic sum and Σ_(j odd) μ(j)/j²=8/π². In particular the joint trimmed coverage at the central scale decays as a constant times (log m)^(−1/π²). This exhibits a genuinely growing arithmetic correction already at the bank-noise window, without identifying the remaining internally exceptional classes.
