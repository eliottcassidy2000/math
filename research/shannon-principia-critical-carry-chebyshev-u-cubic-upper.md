# Second-kind Chebyshev kernel lowers the critical integer carry constant below 9.5

This sharpens the [smooth-tail cubic construction](https://github.com/eliottcassidy2000/math/blob/f5ab3cb9355903642181e5aa10e20b95d5bfec71/research/riemann-principia-critical-carry-cubic-upper-21-smooth-blocks.md) and Gauss's [exterior Legendre-kernel improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797903413286219). Keep their integer ramp, moving-average box and [quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md). The improvement is entirely in the dual norm: use Chebyshev polynomials of the second kind, for which the weight cancels every interior kernel peak.

Let tau=ln(17)/ln(81/64) and let v_* be the unique positive root of
```
(1/pi) integral_0^v (cosh(2 sqrt(u))-1)/u du = 1.
```
Then the unrestricted signed model satisfies limsup L_min(r)/r^3 <= tau/v_* = 9.47290... . In particular 9.5 is a strict sufficient cubic coefficient. This is not a statement about the pinned Collatz phase.

## Outside evaluation measured in the inside L1 norm

Map the tail interval [0,M] linearly to [-1,1], with the left endpoint sent to 1. The polynomials U_k are orthogonal with weight sqrt(1-x^2), squared norm pi/2, and satisfy |U_k(x)|sqrt(1-x^2)<=1 (write x=cos theta). See [NIST DLMF 18.3](https://dlmf.nist.gov/18.3). Expand an arbitrary degree-<r test q in this basis and bound each coefficient using that pointwise inequality. At distance d on the left,
```
|q(-d)| <= [(4/(pi M)) sum_(k=0)^(r-1) U_k(1+2d/M)] int_0^M |q(y)|dy.
```
Unlike bounding each interior kernel term by its unweighted maximum, this estimates the full weighted kernel against exactly the norm seen by the free-amplitude box.

Write M/(r^3) -> C. When u=d r^2/M stays in a bounded interval, arcosh(1+2d/M)=2 sqrt(u)/r+o(1/r) uniformly. From U_k(cosh x)=sinh((k+1)x)/sinh x, a uniform Riemann sum (extend continuously at u=0) gives
```
r^-2 sum_(k=0)^(r-1) U_k(1+2d/M) -> (cosh(2 sqrt(u))-1)/(4u).
```
The fixed ramp contains at most (tau+o(1))r carries of magnitude at most b=17^r. Sum the exterior bound over these sites (spacing r^2/M in u). The normalized dual demand is at most the displayed integral through tau/C, plus o(1). The integral is increasing, with series pi^-1 sum_(j>=1) 4^j v^j/[j (2j)!]. For example tau<12.03 and v<1.267 at C=9.5, and summing the positive series with a geometric bound on its tail gives value <0.998.

## Why the other parts of the construction are unchanged

Use a fixed-width average of the free box (chosen arbitrarily wide after C is fixed). Its adjoint changes p into q with sup difference O(r^-1) times sup q, by Markov's inequality; the same holds on the fixed-normalized-distance ramp after Chebyshev extrapolation. Thus the changed ramp demand is O(b sup q), versus the O(br sup q) scale. The existing geometric exterior term is also O(b sup q). On the tail the unweighted Legendre evaluation bound gives sup q <= (r^2/M) int|q|. Hence all these errors are o(b int|q|). Comparing int|q| to its lattice sum costs a relative o(1), using Gauss's cited L1 Markov bound or composite trapezoid error bounded by the total variation of the derivative of |q|. For the latter, the derivative is piecewise +/-q', so its variation is at most O(r sup|q'|)=O(sup|q|) by ordinary Markov; the sum differs from the trapezoid by at most sup|q| at the endpoints.

For any C>tau/v_*, the normalized demand is strictly less than one. Take the average width large enough that the permitted free amplitudes can reach a fraction of b strictly between that demand and one, while paying the digit factor 17+128/width. There remains a fixed fraction of b for the exact integral quotient rounding, whose disturbance is O(2^r)=o(b). The real support check remains simultaneous in all polynomial directions.

## Three archive bridges

- [Hjelmslev Frobenius shells](../05-knowledge/results/frobenius_prime_power_probe_hjelmslev_spectra_20261210.md) motivate recomputing the transfer in the norm the receiver actually observes, rather than pricing every input coordinate individually.
- [Fractional Petersen footprint](../05-knowledge/results/borsuk_fractional_petersen_footprint_rotation_20261210.md) motivates the weighting step: an overlapping obstruction is cheaper when charged against a shared bounded density rather than counted at each worst point.
- [MRB paired geometric tails](../05-knowledge/results/mrb_euler_zero_transport_digamma_geometric_shift_20261210.md) motivate isolating the short boundary contribution from the integrated profile; the former stays lower order under the changed kernel.
