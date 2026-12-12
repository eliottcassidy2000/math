# Erdős #50: size-biased deletion turns a landing into an exceedance

This connects [the thin prime-tail landing law](https://github.com/eliottcassidy2000/math/commit/d57e7a808c5931609e19ea11eee442baf74f3778) to [the marked exceedance and cusp](https://github.com/eliottcassidy2000/math/commit/44e9273860db6fd9a3372a45cb27e171c4306760). At a landing just above integer k>=2, choose one of the k+1 macroscopic jumps with probability proportional to its size and remove it. The remaining k jumps have exactly the limiting marked law for a k-jump exceedance at the **previous** integer k-1. The deleted jump is determined by the remaining sum. This identifies the marked law, not just its normalizing constant, and does not settle the totient derivative question.

## The exact slice-to-volume identity

For 0<=u<1 and k>=2, put s=k+u. On the slice of k+1 jumps with 0<x_i<1 and sum s, use the density proportional to product 1/x_i in the first k coordinates, and write F_k(u) for its mass divided by (k+1)!. Write I_j for the exceedance volume at threshold j with j+1 jumps and the factorial 1/(j+1)! included. If a jump is selected with probability x_i/s, use symmetry to select the last variable; multiplying the density by x_(k+1)/s cancels its entire singular factor. With the last coordinate eliminated the constraints on the other k coordinates are

    s-1 < sum_(i<=k) x_i < s.

The upper inequality is automatic. Consequently the unnormalized identity and the law of the residual coordinates are

    (k+u) F_k(u) = 1/k! * integral over sum x_i > k-1+u of product dx_i/x_i,
    x_selected = k+u - sum_(i<=k) x_i.

The residual coordinates in this formula are put in uniform random order. In particular the exact landing coefficient is **J_k = I_(k-1)/k**. This gives J_2=pi²/24 from I_1=pi²/12 and gives the large-order expansion directly from the preceding volume expansion, without a second fluctuation calculation. Equivalently,

    (k+u) F_k(u) = integral_u^1 F_(k-1)(v) dv,     F_1(u)=log(1/u)/(1+u).

The recurrence is a finite-mark version of size-biased cancellation for scale-invariant jump intensity; compare [Arratia, Barbour and Tavaré's treatment of the full scale-invariant process](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf). It also recovers the previously known cusp by elementary integration, rather than replacing that result.

## How the slice appears in the prime law

With tail cutoff y and scaled jump sizes as in the thin landing proof, take a fixed integer k>=2 and a landing window k+aδ to k+bδ, 0<=a<b, δ=(log y)^(-β), β>0. Divide out the landing probability. That proof discards the sectors other than k+1 visible jumps with relative error o(1). On the remaining sector, insert any bounded continuous test of the randomly ordered k+1 jump sizes and of their rescaled landing location. To justify the insertion, first restrict jumps to size >=η for a fixed η>0. Approximate the test uniformly by boxes in jump coordinates and intervals in the landing coordinate. The same interval discrepancy proof applies to each intersection, since fixing the other coordinates leaves an interval in the final coordinate; the normalized continuous slice masses converge uniformly as the slice approaches k. The part with any jump <=η contributes O_k(η^(k-1)) of the normalized slab mass as η→0: when that jump is t, the other k deficits have sum at most t, with slice density O_k(t^(k-1)), against dt/t. At most one jump can be so small. The thickened cutoffs in the prime proof have negligible error before taking η→0. This extends the scalar landing result to the joint law: the landing position tends to uniform on (a,b), independently of the marked limiting slice. The bounded continuous size-biased deletion kernel carries this limiting slice to the preceding exceedance volume exactly.

## Large-order geometry after taking the prime limit

For the limiting slice at u=0 write t_i=1-x_i, so sum t_i=1 with k+1 coordinates. Its law differs in total variation by O(1/k) from uniform measure on this simplex. In fact its tilt is product (1-t_i)^(-1). On max t_i<=1/2 its logarithm differs from 1 by between 0 and C sum t_i², whose mean is O(1/k) under uniform simplex measure. Off that region at most one t_i exceeds 1/2, the others contribute a bounded product, and the singular remaining reciprocal is absorbed by the marginal density k(1-t_i)^(k-1), giving exponentially small expected weight. Normalizing proves the total variation bound.

Under these slice laws, as k→∞ a uniformly sampled deficit multiplied by k converges to Exp(1). The deficit of the size-biased-deleted jump has the same limit: conditional on the slice, its index law differs from uniform by at most 1/k in total variation, since sum |t_i-1/(k+1)|<=2. Further, (k+1) times the maximum deficit minus log(k+1) converges to the Gumbel law. These claims follow by writing a uniform simplex point as independent unit exponentials normalized by their sum: the sum divided by k+1 is 1+O_p(k^(-1/2)), while their maximum is log(k+1)+O_p(1). This is an iterated limit (y first for each k), not an estimate uniform for k growing with y.

Archive bridges: the [finite-packet cutoff](./heraclitus_erdos50_finite_packet_critical_cutoff_20261212.md) suggested keeping the conditional split separate from prime approximation; the [anchored simplex](https://github.com/eliottcassidy2000/math/commit/0d76fc8eb41b33d38295e976dda71f1442f113da) suggested eliminating one face coordinate; the [Cox cut spacings](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff) suggested looking at the largest deficit after the uniform simplex reduction.
