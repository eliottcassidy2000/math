# Quantitative density-one recovery for the two-forward twin pool

The [stationary density-one proof](https://github.com/eliottcassidy2000/math/blob/59ef614dbfc377d9ba4ad10b937172bd28c370f4/research/ramanujan-hardy-littlewood-density-one-short-block-pool.md) can be made quantitative without a compactness argument. On a finite cyclic array of nonnegative normalized counts z_i, suppose E z_i²<=K for a uniform index i. If the forward pool P_i=z_i(z_(i+1)+z_(i+2)) differs from 2 by at most eta outside an exceptional fraction q, with eta<=1/20, then

    E |z_i-1| <= C_K [ eta + sqrt(q) log(2/q) ].

Interpret the last term as zero for q=0 by a limit. No upper bound is imposed on the exceptional reports. The logarithm is an upper bound, not claimed sharp.

## Stop high values from hiding near a good index

If M=z_i>=5 and the four reports i through i+3 are good, the next two values are at most 2.05/M. The report at i+1 forces B=z_(i+3)>= (1.95/2.05)M-2.05/M, so the report at i+3 gives z_(i+4)<=3/M. Now the reports at i+1 and i+2 force each of z_(i+1),z_(i+2) to be at least 1.95/(B+3/M). Feeding these into the report at i yields B >= (3.90/2.05)M-3/M >= (3/2)M. Iteration for r steps gives, for a uniform index,

    Pr(z_i>=5) <= (3r+1)q + K/[25(3/2)^(2r)].

Indeed either a bad report occurs in the checked segment or z_(i+3r) is that large; cyclic translation preserves its second moment. This bound works on a finite array even if indices wrap.

## Convert a clean bounded patch into a pointwise estimate

If all reports and sites needed through depth 3s+3 near i are good and below 5 respectively, the values participating in the recurrences are also bounded below by 1.95/10. Set u_i=log z_i. The logarithm of the forward recurrence reads

    u_i = -w_i u_(i+1) -(1-w_i)u_(i+2) + O(eta),

with the weights in [delta,1-delta] for an absolute delta>0, by integrating the gradient of log((exp(x)+exp(y))/2) on the bounded range. Substitute the equation at i+1. The positive coefficient w_i*w_(i+1) and negative coefficient -(1-w_i) meet at i+2, so the absolute total of coefficients falls by at least 2delta². Iterating for s such steps gives |u_i|=O(eta+rho^s) on the patch, for a fixed rho<1. The same estimate holds for |z_i-1|.

The exceptional fraction of patch origins is O_K(s[rq+(3/2)^(-2r)]), by the high-site bound and a union bound. Cauchy–Schwarz charges its contribution to the mean absolute error by the square root of that fraction. Take r and s to be sufficiently large constant multiples of log(2/q), yielding the asserted bound.

## What remains arithmetic

For the actual prime blocks the [unconditional second-moment sieve bound](https://github.com/eliottcassidy2000/math/blob/59ef614dbfc377d9ba4ad10b937172bd28c370f4/research/ramanujan-hardy-littlewood-density-one-short-block-pool.md) supplies K at the proposed scale. Two wraparound indices in each shell may be counted as exceptional. The small uniform ratio variation of the expected block counts changes the tolerance by o(1), using nonnegativity on the good reports. Thus any quantitative convergence in probability of the marked four-prime pool gives a quantitative cumulative count bound through the displayed estimate. No such convergence is established here.
