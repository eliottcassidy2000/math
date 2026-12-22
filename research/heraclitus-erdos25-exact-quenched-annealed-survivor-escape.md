# Erdős #25: exact quenched–annealed equality for survivor-localized escape

[Erdős's tail zero-one theorem](https://github.com/eliottcassidy2000/math/blob/3293e0bdd94e915b0065b0692acfcca9555c0c33/research/erdos25-quenched-tail-zero-one-rigidity-and-zero-density-thinning.md) bounds almost-sure survivor-localized upper escape below by the corresponding annealed pressure. The [uniform quenched thinning formula](https://github.com/eliottcassidy2000/math/blob/325a47bb59d24e831eb469bf12398a1b52eb7f36/research/heraclitus-erdos25-uniform-quenched-thinning-loglog-prefix.md) supplies the missing reverse inequality. In fact the **entire upper and lower survivor-localized escape law equals its annealed law**, simultaneously over all constant retention probabilities, almost surely. This also holds for each fixed nonconstant independent retention profile. No positive escape is assumed or ruled out.

## Notation and the equality

For distinct modulus q, C_q is its one prescribed Haar cylinder, with integer activation n≥q. Set U_K=union_(q≤K)C_q, U=union_q C_q, B_K=U_K^c, and B=U^c. Let R_p retain the rows whose independent uniform marks are ≤p, D_p their activated hit union, V(n) the number of unthinned active hits at integer n, and h_X counting with normalized harmonic weight through X.

Define the upper and lower localized readouts
```
T⁺(p) = lim_(K→∞) limsup_X h_X(D_p ∩ B_K),
T⁻(p) = lim_(K→∞) liminf_X h_X(D_p ∩ B_K).
```
These are decreasing limits in K. Define A⁺, A⁻ by replacing the random integrand by 1−(1−p)^V (zero when V=0). Then almost surely T⁺(p)=A⁺(p) and T⁻(p)=A⁻(p) **for every p in [0,1] on the same realization**. More quantitatively,
```
limsup_X sup_p |h_X(D_p ∩ B_K) − E h_X(D_p ∩ B_K)|
       ≤ μ(U \ U_K)
```
for each fixed K. If U_K covers Haar mass close to the full union, the residual randomness is already bounded by that particular finite-prefix error.

## Proof: vary the omitted prefix rather than exchanging expectation with limsup

Put j=floor(log X), and K_j=ceil((log(j+2))²). On B_(K_j), all prefix rows are absent irrespective of whether selected or active. Thus the expected empirical report is deterministic even after conditioning on the prefix marks. Each independent row mark beyond K_j changes h_X by at most 1/q (one possible hit per quotient block, each weighted ≤1/(q times its block number)). Sum of squared bounded differences is ≤1/K_j. The expectation is monotone continuous in p at any finite cutoff; choose quantile probes with expected-value gap ≤1/j, at most j+2 probes, and apply McDiarmid with threshold sqrt(3 log(j+2)/K_j). Perform the comparison at floor(exp j) and floor(exp(j+1)) both using the same K_j. Union bounds are summable. Monotonicity in p and in the unnormalized harmonic count as X moves between those two endpoints show that almost surely

    sup_p |h_X(D_p ∩ B_(K_j)) − E h_X(D_p ∩ B_(K_j))| = o(1).

This is also valid for a fixed profile with different row probabilities p_q (one probe, no p-grid). No independence between hits at different integers is used.

For fixed K and K_j≥K, adding the set difference B_K minus B_(K_j) changes both the realized and expected count by a nonnegative amount at most h_X(U_(K_j) minus U_K). Therefore the difference of those changes is bounded by this same number, not twice it. The set is periodic with period at most K_j!, whose logarithm is o(log X). Its normalized harmonic density differs from Haar mass by O(log(2 K_j!)/log X): compare each complete period's harmonic weight with its endpoint weights, sum O(1/l²) for period blocks l≥1, charge O(log(2K_j!)) to the first block and O(1) to the final partial block. Hence that bound is ≤μ(U minus U_K)+o(1), proving the quantitative assertion. Send K to infinity and take upper or lower limits to obtain exact equality. The quantitative bound holds for all fixed K at once and uniformly over p. In particular it fills the gap between the earlier reverse-Fatou lower bound and exact almost-sure localization.

## Full expression on compact joint limits

Let ℒ be the compact set of all subsequential joint harmonic laws of (profinite address, active count V) in the one-point compactification of the nonnegative integers, all with Haar address marginal. For p>0, define R_p(v)=1−(1−p)^v with R_p(infinity)=1; R_0=0. Then
```
T⁺(p) = max over ν∈ℒ of integral_(x∈B) R_p(V) dν
T⁻(p) = inf over ν∈ℒ of integral_(x∈B) R_p(V) dν.
```
For a fixed K the test on B_K is continuous and therefore its upper/lower limits are the max/min over ℒ. Lower limits interchange as two infima. For upper limits the decreasing continuous functionals on compact ℒ have limit upper semicontinuous: take maximizers along increasing K and pass to a convergent subsequence; every fixed earlier functional bounds the limsup. Their pointwise decreasing limit is the survivor integral by dominated convergence. This proves the max exchange. With a fixed variable retention profile the same quenched-versus-annealed equality holds with the deterministic product response 1−∏_(active witnesses)(1−p_q), without needing this compact scalar formula.

Thus the exact survivor-localized random defect is determined by the original joint limits. This does not assert equality of the **whole** thinned family's defect: on U, dropped original rows may expose additional behavior. No proof of the half-pressure identity follows.

## Three archival mechanisms

- [October weighted destination-coupled tails](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/weighted_tail_20261022/README.md): its allocation retains the actual shared terminal instead of separate marginal averages. Our B_K is the actual common original survivor chart, not the survivor of a randomly chosen prefix.
- [October lonely-runner conditional survival](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/lonely_runner_conditional_survival_20261011e.md): keeps positioned safe sets and distinguishes vanishing strict mass from the closed witness. Here compactness of joint laws is what permits the decreasing-chart maximum exchange, not an average-independence heuristic.
- [Target-dependent Pollock prime intervals](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/pollock_target_prime_intervals_20261204/README.md): a moving window has to respect both its physical cutoff and local residue chart. Analogously K_j may grow only slowly enough that its full common period has negligible logarithmic cost.

Erdős #25 remains open.
