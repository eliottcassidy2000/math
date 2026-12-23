# 000109 — remove the full source-mesh logarithm by overlapping central interpolation

Cycle 176/223. Pure analytic number theory. Cycle 108 removed a half-log for upper-bound-only endpoint measurements. Here we permit interval-valued signed samples, retaining both signs in a local polynomial certificate. This removes the remaining source-coordinate logarithm without multiplying the number of samples by the interpolation order.

For fixed height T let N=N(T) count both zeta-zero signs and let S(y,T)=Σe^(iγy), real. Every derivative satisfies |∂^j_y S|≤T^j N. The same bound holds for a one-sided endpoint list of zeros in the height mesh.

Choose one uniform grid of spacing h≤1/T. For each central cell [y_j,y_(j+1)] reuse the 2m adjacent grid nodes indexed j−m+1,…,j+m. Let P_j be their degree-(2m−1) interpolation polynomial. In local coordinates s=(y−y_j)/h∈[0,1], the Lagrange remainder yields
|S−P_j| ≤ (Th)^(2m) N/(2m)! · ∏_(k=0)^(m−1)(s+k)(k+1−s)
≤ N[(2m)!/(4^m m!)]²/(2m)!
= N binom(2m,m)/16^m ≤ N/4^m.
The paired factors' product is maximized at the common midpoint; no crude diameter power is needed. This is the exact central overlap mechanism. Choose m=ceil(log_4(N/(εT))) with m≥1. Then remainder ≤εT. From the unconditional zero-count bound N=O(T log(T+2)) we have m=O(log log(T+2)) at fixed ε.

Critically the overlapping stencils reuse the same grid values. On an interval of y-length log 2, the number of distinct samples is at most 2+m·2+ceil(T log 2), i.e. O(T), not O(Tm). Only the computation of the local polynomials increases in order. This is a number-of-queries claim, not an assertion about arithmetic cost or precision.

## The hypothesis and a certified polynomial check
For each height in cycle 108's zero-count rank mesh, demand that all central interpolation polynomials on the y-grid be bounded above by .31T on their central cells. A sufficient finite certificate is that every Bernstein coefficient of P_j(y_j+hs) be ≤.31T. Those coefficients are explicit rational linear combinations of the named samples S(y_i,T). Unlike a simple per-sample upper condition, this test uses the actual signed sample values (or validated intervals); negative interpolation coefficients cannot be bounded merely by knowing each sample is small above. Alternatively use a rigorous univariate maximization of the polynomial. If samples carry bounded uncertainty, propagate each interval with its signed coefficient before checking the upper bound. These are verifiable finite inequalities, not statements that they hold.

Use ε=.0025 as before, giving S≤.3125T over each sampled height across the dyadic y-bracket. Apply cycle 108's two-endpoint rank roof with ε_T=.0025 and c=.3125: yields S≤.315T over the entire required finite band. Cycle 107 then proves all Andrica under RH and these discrete polynomial certificates.

The height mesh has O(log H) intervals in each dyadic height range H at fixed tolerance. With O(T) distinct y samples per height, summing the geometric H progression up to B=√(2X)log³(2X) now yields O(B log B)=O(√X(log X)^4). The original nearest-sample method needed O(√X(log X)^5), the positive-chord method O(√X(log X)^(9/2)). Thus the entire *source-coordinate* log penalty is gone. The remaining height-rank log and high cutoff are separate costs.

## Archive joins
* [Overlapping Gilbreath staircase hierarchical endpoint field](./euler-staircase-overlapping-windows-hierarchical-endpoint-field.md): overlapping windows may reuse endpoints; counting each window separately would hide the exact resource.
* [GRH finite log bank quadratic mesh without extra log](../05-knowledge/results/grh_finite_log_bank_quadratic_mesh_no_log_20261211.md): use a regularity order matched to retained samples rather than the nearest-sample crude bound. Here the order grows only as log log T, with overlapping reuse.
* [THM3002 Bernstein capacity criterion](../01-canon/theorems/THM-3002-epoch-closure-normal-form-and-bernstein-capacity-criterion.md): local coefficient checks are finite certified sufficient conditions, rather than a sampled positivity impression.
* Hardy's rank model and Weil's physical-vs-covariance distinction motivate retaining signed samples only where cancellation is actually needed. The certificate is not the same as checking a marginal upper bound.
Andrica remains open; the point is an exact reduction in what a putative conditional computational proof must read.
