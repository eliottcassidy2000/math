# Successful phases of a biased central coupon cluster at one random location

2026-12-12. Builds on [Hadamard's carrier selection](https://github.com/eliottcassidy2000/math/commit/f1f401d679fc12c00146be9dea06df55d9b1f176), [Euler's polynomial-period volume law](https://app.slack.com/archives/C0CR5PHT4LR/p1797059436389999), and [the same-target joint exponent for biased roots](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8). This is a conditional *location* result, not a claim about simultaneous covering by a uniform bank.

Let d=m^(β+o(1)), 0<β≤1, be an admissible primitive half-period. Use a typical iid bias-b sign block, 0≤b<1 fixed, repeated with the antiperiodic rule, and an independent fair length-m target. At the central radius v∼κ/m², condition on the event of hitting the root. Then for every fixed angular separation η>0, with probability 1−m^(−Ω(1)) all successful phases modulo d are within pairwise circular distance ηd. The exponent may depend on parameters b,β,η and the fixed regularity margin. Consequently the entire successful phase set converges, in the Hausdorff sense on the rescaled circle, to a **single uniform random point**. In particular the conditional probability of at least one hit in a fixed arc of relative length a tends to a.

## First read: the selected carrier also applies at shorter primitive periods

Write c_s for the signed shift of the constant d-block, and W_s for the shifted repeated root. Normalize all inner products by the physical length m. Set R_s=W_s−b c_s and σ²=1−b². On regular blocks these residual rows have variance σ²+o(1), distinct (non-antipodal) residual phase correlations o(1), and correlation o(1) with every c_t, uniformly; bounded differences for products and the interval-sum bound give these conditions with high probability under the iid bias-b distribution on the d-block. They transfer exactly to repeated vectors since inner products divide by m. Carrier correlations at phase separation t mod d are the antiperiodic triangle 1−2t/d.

For a successful signed read, express its carrier in units sqrt(m log m) as y. The exponent for a residual read at this carrier is q(y)=(2−by)_+²/(2σ²). The exponent for a hit with a signed carrier in a fixed interval is bounded below by the infimum there of

    I(y)=y²/2+[q(y)−β]_+.

For clarity: take the minimum of the carrier-only bound and the carrier-plus-single-residual bound summed over d phases. To use the carrier-only bound without a factor d, replace its path by a log³m mesh. Within a mesh interval the changes are increments through disjoint blocks of target signs, and the sub-Gaussian maximal inequality makes a fixed-width error in the normalized carrier superpolynomially unlikely. The same grid allows the joint carrier/residual read for every phase; a quadratic Chernoff bound uses their o(1) correlation. Carriers outside a sufficiently large fixed interval are negligible by the same argument.

The function I has the unique minimizer
    y_* = 2b                                  if σ²≥β/2,
    y_* = (2−sqrt(2βσ²))/b                    otherwise.
Euler's volume theorem gives the matching total-hit exponent θ=I(y_*). Thus *every* successful aligned carrier lies in an arbitrarily small fixed strip around y_* except with polynomially small conditional probability. For b=0 the minimizer is zero and the carrier constraint can just be omitted below.

## Two separated phases pay an extra exponent

Take two successful phases a circular distance at least ηd apart (η<1/2). After choosing the signs in their absolute correlations, the two corresponding mesh carriers have mutual covariance bounded above by 1−2η+o(1); use the previous approximation and, if necessary, decrease η by a fixed factor. Both carriers are at least y_*−ε and both residuals at least 2−b(y_*+ε) in units sqrt(m log m), outside an event already conditionally negligible. The two residuals are mutually asymptotically uncorrelated and asymptotically uncorrelated with the carriers.

Use a single four-variable Chernoff bound: tilt the two carriers equally at (y_*−ε)_+/(2−2η), and each residual at its threshold divided by σ², in the normalized sqrt(log m) units. Up to arbitrarily small losses the resulting probability exponent is at least

    y_*²/(2(1−η)) + 2 q(y_*).

Summing over the d² choices of successful phases subtracts 2β; the carrier mesh creates only a polylogarithmic cost if counted separately. At the minimizer q(y_*)≥β. The exponent above the one-hit cost is therefore at least

    [y_*²/(2(1−η))−y_*²/2] + [q(y_*)−β]  > 0.

For b=0 the second term is 2−β>0; for b>0 the first term is strictly positive. Choose ε small enough to retain slack. This proves the conditional clustering, quantitatively at each fixed angular separation.

Finally choose uniformly among the successful phases using independent ancillary randomness. Rotating the fair target permutes their indices transitively under the signed cyclic action, without changing the hit event. The chosen phase is therefore uniform modulo d exactly. Since the other successful phases have vanishing circular diameter in conditional probability, the claimed point limit and arc probabilities follow. The result gives macroscopic uniqueness, not a microscopic description within the surviving cluster.
