# Cell-scale weights recover the lane with half the resolution exponent

[Gauss's one-ledger plus zero reconstruction](https://github.com/eliottcassidy2000/math/blob/5fc03f524032527d3566c4789b868e711969a479/research/gauss-gilbreath-one-ledger-and-zero-identify-lane.md) uses a fixed power p. The same pair of observations is substantially better conditioned when p grows like the cell index: the zero then samples a Taylor neighborhood of radius 1/k in the lane, rather than 1/k².

Fix s and let p_k/k→a∈(0,∞), using a known exponent p_k for each k. Let f(x)=M(s+x)−Δ(s+x) be the analytic lane loss, f(0)=f'(0)=0 and f''(0)>0. Read the signed tail T_k at sk and its first smooth zero at fractional offset u_k. From the [cell-scale zero law](https://github.com/eliottcassidy2000/math/blob/f8ceb3f483b73659be04e82939837cb439f8472f/research/gilbreath-curvature-zero-cell-scale-weight.md),
```
u_k → u(a) = log(2 sinh(a/2)/a)/a ∈ (0,1/2).
```
Normalize the observed tangent tail by τ_k = k (sk)^(p_k) T_k/s. Exact integration on the count-k branch gives
```
−τ_k = ∫₀^u_k (1+v/k)^(−p_k) f''(s v/k) dv.
```
This same-frame identity keeps the observation point and tangent weight attached.

If the first differing term of two losses is b x^r, r≥2, their exact paired data detect the difference at scale k^(−r+2) in the normalized tail. Its coefficient in the integral at the common observed cutoff is
```
b r(r−1) s^(r−2) I_r(a),
I_r(a)= ∫₀^u(a) exp(−a v) v^(r−2) dv >0.
```
Dominated convergence proves this at each fixed r. In particular, starting with degree two, one can subtract exact contributions of already recovered coefficients and divide by the known sensitivity. No asymptotic rate for p_k/k→a is needed: in each subtraction use the actual kernel (1+v/k)^(−p_k) and actual measured u_k.

The sufficient precision for identifying degree r is
```
normalized tangent tail error o(k^(−r+2)),
location error o(k^(−r+2)).
```
The equivalent raw tail error is o((sk)^(−p_k) k^(−r+1)). The integral derivative in u is bounded and bounded away from zero near the interior cutoff because the weight tends to a nonzero exponential and f''(0)>0. Thus a location perturbation enters at its own size. This compares to the fixed-p location threshold o(k^(−2r+3)); beyond quadratic order the needed number of powers of k is nearly halved. One must normalize the tail before discussing its polynomial resolution, since its raw size includes the known, rapidly decaying (sk)^(−p_k) factor. As before, the lane loss is identified, not the common linear gain M itself.

For a bounded fixed a, I_r can be evaluated by the elementary finite incomplete-gamma formula
```
I_r(a)=(r−2)! a^(−r+1) [1−exp(−a u(a)) Σ_(j=0)^(r−2) (a u(a))^j/j!].
```
For each degree r its sensitivity vanishes as a↓0 and as a→∞, so an optimal interior measurement weight exists. This is a different design question from maximizing the observable zero's displacement; simply pushing the cut toward the switch eventually suppresses the usable weighted signal.

The gain in resolution is the same structural distinction as the [same-frame marked height comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), the [cross-fold Rule 30 read](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7), and the [cell-scale distinction between atom and zero](https://github.com/eliottcassidy2000/math/blob/41ab244802ee396a2924de55abfc47714d992e0c/research/euler-gilbreath-cell-zero-atom-exact-derivative.md): increase what the same comparison can actually see rather than average away the marked coordinate. This reconstructs an analytic Gaussian-model germ, not a function of actual primes with certified errors.

## The best weight for a high derivative

Let a_r be any maximizer of I_r(a) on a>0. As r→∞,
```
a_r ∼ sqrt(2r log r),
log max_a I_r(a)=−(r−1)log 2 − [1+o(1)] sqrt(2r log r).
```
This is a design asymptotic for the model's known sensitivity coefficient, not a statement about estimating derivatives whose degree grows with the discrete bank. At the recommended weight the logarithmic distance before the first atom competes with the exponential attenuation at that atom.

For proof put m=r−2, R=m+1, L_*=sqrt(2R log R), and u=u(a). If a≤m/u, the integrand is increasing over [0,u], giving an upper bound u^(m+1)exp(−au); restricting to the last interval of length u/(m+1) gives a lower bound within a factor at least c/(m+1) because (1−1/(m+1))^m is bounded below. Thus
```
−log I_r(a) = R log 2 − R log(2u)+a u+O(log R).
```
If a>m/u then a>2m and the complete gamma integral gives I_r(a)≤m!/a^(m+1), exponentially worse by order R than the trial a=L_*. The trial has extra loss only (1+o(1))L_* after R log 2. For any maximizing a, it follows that a→∞ (bounded a keeps u bounded away from 1/2, losing order R) and that a=O(L_*) (the term a u alone bounds it once a→∞). Since u=1/2−log(a)/a+O(exp(−a)/a), the term −R log(2u) is at least 2R log(a)/a up to an exponentially small relative error. The function log(a)/a decreases for a>e; comparing to a small fixed multiple of L_* forces a≥cL_* for some c>0. On this compact range of ratios, if a=B L_* the extra loss divided by L_* is uniformly (B+1/B)/2+o(1) by direct expansion. Its unique minimum is B=1, proving both claims.
