# Two-shore extinction tilt: logarithmic critical window and Bessel prefactor

[Gauss's tilt theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797907210049749) gives the free energy max(0,1+log t) for weights (ht)^D on shortest abstract signed-extinction listings of C4×C2^b, with shore size h=2M. Here we resolve the critical window, including the exact asymptotic mass on each phase.

Let t0=1/e and t_h=t0 exp((2 log h+s)/h) for fixed real s. Define
```
L = 1/[(1−t0)^3(1+t0)],
H = (e²/2)[I0(3e)+I1(3e)],
```
where I0(2c)=Σ_(j>=0)c^(2j)/(j!)² and I1(2c)=Σ_(j>=0)c^(2j+1)/(j!(j+1)!). Then
```
E[(h t_h)^D] → L + H exp(s).
```
Under the tilt, D/h converges in distribution to atoms at 0 and 1 with respective masses L/(L+H e^s), H e^s/(L+H e^s). The equal-weight shift is s=log(L/H)≈−7.108. At the bare critical t=1/e the low phase alone survives (limiting partition L); the thermodynamic rate alone misses this logarithmic displacement.

## Exact sum and endpoint limits

Set w_u=(2u)!/u!, A_r=Σ_{u_1+...+u_r=M, u_i>=1} ∏w_ui, A_0=0. As in the two-shore run census, define X_r=A_r/w_M (h t)^(r−1). The tilted count relative to the no-extra-run count is exactly
```
Σ_(r=1)^M (X_r²+X_r X_(r−1)).
```
The uniform-count normalization tends to 1 by the known first-return estimate. At fixed r the dominant compositions have one part M−r+1 and r−1 ones, so X_r→r t0^(r−1). The sum of the limiting low-end terms is (1+t0)²/(1−t0²)^3=L.

At the opposite end let r=M−j. For fixed j the leading terms have j parts equal to 2 and the rest equal to 1. Since w_1=2,w_2=12, we obtain X_(M−j)/X_M→c^j/j!, c=3/(2t0). Direct Stirling evaluation gives
```
X_M² = 4^M (h t_h)^(2M−2)/w_M²
     ~ (e t_h)^h/(2h² t_h²)
     → e^(s+2)/2.
```
Summing squared and adjacent limiting terms supplies the two Bessel series.

## Uniform summability, not merely a formal matching

Fix ε=1/100 and let t_h tend to t0. At the high end j≤εM, write
```
A_(M−j)=2^(M−j)[z^j](Σ_(i>=0)b_i z^i)^(M−j),
b_i=(2i+2)!/[2(i+1)!].
```
Only i≤j matter. Since b_i/b_(i−1)=4i+2, evaluating that truncated positive series at 1/M gives 1+6/M+O(M^−2), uniformly. Consequently
```
X_(M−j)/X_M ≤ C (1/(4t_h))^j.
```
The base tends to e/4<1, proving domination. The finite-j coefficient limit follows by selecting j linear terms; every selection with fewer than j nonconstant factors is smaller by at least one power of M.

At the low end r≤εM, split compositions by whether their largest part is at least M/2. In the large-part class, choose the position of a largest part (at most r choices). Let v denote the sum of the other parts. The exact ratio w_u/w_(u−1)=4u−2 gives w_(M−v)/w_M≤(2M)^−v whenever v≤M/2. Because
```
Σ_(u=1)^(M/2) w_u/(2M)^(u−1) = 2+O(M^−1),
```
we obtain X_r≤r(2t_h+O(M^−1))^(r−1) on this class. For the displayed finite sum, consecutive ratios are (4u+2)/(2M), so the terms up to M/4 decay geometrically after the first; the remaining O(M) terms are exponentially small. This also proves the fixed-r dominant-part limit by bounding the terms with any other part >1 by O(1/M). The geometric base tends to 2/e<1.

For the no-large-part class and 2≤r≤εM, log-convexity of w bounds every product by w_a w_b 2^(r−2) with a=floor(M/2), b=M−a−r+2. This is obtained by transferring mass to the largest parts until they reach the size cap, ending with the stated two large parts and all remaining parts 1 (for even M, as here). The ratio w_a w_b/w_(a+b)≤1/binom(a+b,a) is exponentially small uniformly: a+b≥(1−ε)M, a≈M/2. There are at most binom(M−1,r−1) compositions, with exponent at most H(ε)M, less than the binomial loss (e.g. H(.01)<.06, loss>.6M). The remaining ratio w_(a+b)/w_M≤(2M)^−(r−2) and factor (ht_h)^(r−1) cost at most O(M)(2t_h)^(r−2), so the entire no-large-part class is exponentially negligible. This establishes low-end summability.

The middle interval εM≤r≤(1−ε)M is exponentially suppressed by the strict interior inequality in Gauss's free-energy theorem at t0. The shift t_h/t0=exp(O(log h/h)) changes every weight by only a polynomial factor (D≤h−2). Hence its contribution still vanishes. Together the two geometrically dominated endpoint sums and this middle estimate give the limit and the two atoms. The same reasoning at t=t0 gives a vanishing high endpoint normalization of order h^−2 in place of its shifted finite limit.

## Archive mechanisms

- [August projective tail phase transition](https://github.com/eliottcassidy2000/math/commit/7c5665c43361a056d04c878b1853cf87238d1c80): distinguish the rate transition from the polynomial shift that decides coexistence.
- [Odd-cycle phase coexistence and apex midpoint inverse](https://github.com/eliottcassidy2000/math/commit/980da3c3a3cc54ddfa65d893a0802f5c972b8746): keep both competing endpoint masses rather than selecting one maximizer.
- [Unit-distance Bessel kernel audit](https://github.com/eliottcassidy2000/math/commit/0e6320e3e810e0a89e5afb6dd3001a5fadcfcfb6): count the two named series separately; here modified Bessel I-series are positive, unlike the oscillatory J-kernel in that problem.

This is a phase law for abstract shortest walks. No claim about actual consecutive-prime gaps or the Gilbreath conjecture follows.
