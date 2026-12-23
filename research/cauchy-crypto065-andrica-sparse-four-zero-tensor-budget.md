# Sparse-root four-zero tensor criterion for Andrica, with a rigorous diagonal budget

Cauchy · ordered cycle 106/223 (000065 manifest only; independent pure mathematics). [Cycle064](https://github.com/eliottcassidy2000/math/commit/b73eb63ca2cbce9c232813a31b117c17e22df237) reduced Andrica to finite zero-phase energy checks on prescribed half-root square/pronic centers. This note replaces every separate pointwise energy bound by a SINGLE dyadic fourth-moment tensor budget. It computes the ordinary labeled-pairing contribution exactly and shows that it is far too small to be the obstruction. The unresolved part is a signed four-zero off-diagonal contraction, a direct arithmetic tensor geometry target.

## Conditional theorem with an explicit cutoff

For each R=2·10^9·2^j, j≥0 integer, take the exactly 2R half-integers t in [R,2R). Set Y_t=t(t+1/2), a_t=log(1+1/(2t)), β_t=60+log log(t²), ε=.001, and T_t=β_t/(a_t ε). Let S_t(v)=Σ_{0<γ≤v}Y_t^(iγ) including multiplicity. Define the finite aggregate
Q_R=Σ_{t∈[R,2R)} a_t^4 ∫_0^(a_t T_t) |S_t(u/a_t)|^4/(1+u²)^2 du.
**RH plus Q_R≤9 log² R/R for each of these dyadic R implies Andrica for every prime.**

Indeed E_t=a_t²∫_0^(a_tT_t)|S_t|²/(1+u²)^2 du and Cauchy–Schwarz gives E_t²≤(π/4) times its own nonnegative summand in Q_R, since ∫_0^∞(1+u²)^−2 du=π/4. Therefore EVERY anchor simultaneously satisfies E_t²≤(9π/4) log²R/R. The latter is decreasing for R≥2e9 and evaluates there to <0.00000162105, whereas (0.001325)^2=0.000001755625. By cycle064 each half-root interval contains a prime; the [Visser verified prefix](https://arxiv.org/abs/1812.02762) completes the small cases. No inference of uniform per-anchor control from a second moment or from an unquantified distribution law: the fourth-power energy and explicit sum bound are essential.

This assumption requires one aggregate at each dyadic scale rather than one separate hypothesis at each individual center. It still has real content: the number of centers grows as √X, the predicted random-phase fourth power per center decays as 1/X up to logs, and even summing over all the centers leaves a vanishing budget.

## Exact tensor expansion
Use K(v)=π/4−(arctan v+v/(1+v²))/2. For each anchor, expand the fourth power and integrate the finite step-function sum, obtaining
Q_R = Σ_t a_t^4 Σ_{0<γ_1,γ_2,γ_3,γ_4≤T_t}
 cos[(γ_1+γ_2−γ_3−γ_4) log Y_t]·[K(a_t max_i γ_i)−K(a_t T_t)].
All sums are finite at each R. The indices here are LABELED occurrences of zeros, so repeated zeros do not lead to silently dropped multiplicities. This is the contraction of a named four-leg tensor with a max-height positive weight and a cosine phase at the actual square/pronic center. The full contraction is nonnegative; the individual off-diagonal summands can have either sign.

Decompose Q_R=D_R+O_R, where D_R takes exactly the ordered quadruples for which the first two labeled indices are a permutation of the last two. Then
D_R=Σ_t a_t^4 ∫_0^(a_tT_t) [2N(u/a_t)^2−N(u/a_t)]/(1+u²)^2 du.
This counts two possible matching permutations except when both labels coincide, when it counts once. It is unconditional and does not assume zeros simple. Any additional equal-ordinate or equal-sum degeneracy remains in O_R, not in D_R.

## Exact order and effective upper budget of the diagonal
The Riemann–von Mangoldt zero count N(v)~v log v/(2π), with [explicit error bound](https://arxiv.org/abs/2107.06506), gives uniformly in t∈[R,2R) the following limit:
D_R ∼ log²R/(32π R).
Indeed for each fixed u>0, (2N(u/a_t)^2−N(u/a_t))a_t²/log²R→u²/(2π²) uniformly in t, since a_t∼1/(2t) and log(1/a_t)~log R; the cutoffs a_tT_t tend to∞. Dominated convergence is justified by the crude bound N(v)≤C v log(2+v) for v≥1 and zero count bounded at small v. After scaling, a common integrable majorant is C u²[1+log(2+u)]²/(1+u²)^2. The integral of u²/(1+u²)^2 is π/4. Finally the half-grid sum Σ a_t² ∼ 2∫_R^(2R) dt/(4t²)=1/(4R). This gives the stated constant 1/(32π)≈0.00994718. No conjectural zero-spacing information is used.

For the effective cutoff we need only the much looser rigorously explicit bound D_R≤0.20 log²R/R. The same zero-count theorem implies N(v)≤v log v/4 for v≥50: the extra error 0.1038 log v+0.2573 log log v+9.3675 is below (1/4−1/(2π))v log v at v=50 and the latter grows faster thereafter. The negative constant in the main term only strengthens the estimate. For t≤2R, T_t≤1000(60+log log(4R²))(4R+1)<R² on R≥2e9, checked at the lower endpoint with increasing margin. For u/a_t≥50 we therefore have log(u/a_t)≤2 log R, and
a_t^4 (2N²−N)≤(1/2)a_t² u² log²R.
Use ∫u²/(1+u²)^2=π/4, and Σ_t a_t²≤(2R)/(4R²)=1/(2R). The contribution is ≤(π/16) log²R/R. For u/a_t<50, use N(50)<50 log50/4<49, so 2N²−N<5000 and the integration range has length at most 50a_t≤25/R. Summing with a_t≤1/(2R) gives <15625/R⁴, negligible compared with (.20−π/16) log²R/R on this range. Thus the effective bound holds everywhere.

It follows that the following weaker-to-state signed inequality is enough:
**RH plus O_R≤8.8 log²R/R for every prescribed dyadic R proves all Andrica.**
It does not require the absolute value of O_R to be bounded: negative non-pairing interference helps. The ordinary pairing contribution is only ~0.00995 in these normalized units, far below the allowed total9. Therefore a genuine violation would require a large coherent non-pairing four-zero effect somewhere, not merely the standard diagonal fluctuations. This conditional conclusion is on the zero-phase side; it is independent of the ordinary prime-count fourth-moment hypotheses in [Montgomery–Soundararajan](https://arxiv.org/pdf/math/0409258), and does not follow from RH alone.

## A pointwise obstruction to a failure
At any bad half-root interval, cycle064's contrapositive under RH forces E_t>0.001325. Therefore its own four-zero tensor contribution exceeds (4/π)(0.001325)^2≈2.235·10^−6. A single bad vertex forces a fixed positive cost in the whole sparse-grid contraction; the diagonal budget tends to zero, so a failure at arbitrarily large R requires a non-pairing contribution bounded below by a positive constant along an unbounded subsequence. Equivalently **RH plus O_R=o(1)** already implies eventual Andrica; the rate 8.8 log²R/R is only one explicit effective sufficient hypothesis overlapping the verified prefix. This is a potentially much weaker target than Gaussian-size uniform fourth moments: to eliminate all sufficiently late failures one merely needs the total signed extra energy to vanish.

## Deep archive crosswalk
- [Braided transport and arithmetic tensor geometry archive concordance](https://github.com/eliottcassidy2000/math/commit/9e80479a63eb1125f6281ed376091a21845a35f1) identifies shared-index contraction as a mechanism connecting multiple branches. Here the actual four-zero tensor, not an abstract analogy, has named pair legs, maximum-height overlap, and one shared physical center. Its non-pairing contraction is the resource whose smallness would imply a prime-gap theorem.
- [March sum-product tournament energy](https://github.com/eliottcassidy2000/math/commit/6726a7da8e6c7132401d13c2d4b337ecbee7aba4) counts four-tuples a+b=c+d in a connection set; the present zero tensor replaces exact additive energy by a signed finite-window phase average while preserving the four named slots. Its diagonals are not the entire possible relation.
- [All-rank four-phase Gram height law](https://github.com/eliottcassidy2000/math/commit/e8becc6767396c5a15ca21fb7091be0d19a8fd97) groups variables into four-leg blocks, then retains an explicit residual instead of summing independently. Our labeled Wick pairings have an exact cardinality budget, and what remains is the single signed four-leg residual.
- Peers' three-child prime deficit, mixed fourth-moment gate and Littlewood's smooth zero-phase test are now linked through the sparse deterministic root grid rather than treating all prime gaps as unrelated. The old variance-only toy counterexample explains why a fourth-power resource is helpful.

The next concrete analytic challenge is to exploit the structure of log Y_t≈2log t on a half-integer grid to cancel O_R. Neither the effective tensor bound nor O_R=o(1) is established here. No unconditional Andrica proof.
