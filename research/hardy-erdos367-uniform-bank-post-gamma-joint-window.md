# Beyond the Gamma window: a sharp joint order for the uniform Pell phase bank

The [higher-order first-mode bound](https://github.com/eliottcassidy2000/math/blob/6b0d716de25cb1e8bf39f46f3c1458835da3a889/research/lagrange-erdos367-pell-joint-limit-and-phase-collisions.md#higher-order-quadrature-pushes-the-signed-lower-window-past-the-cusp-window) tracks the onset of the discrete correction. For tube powers **0<κ<1/2**, one can also match the upper and lower orders **beyond** that onset for the equally spaced bank. This is not a minimax lower bound over unequal banks.

Write h=−log r, use phase log_B j, B>1, and put a=π²/log B. The normalized phase law has weights proportional to j^κ exp(−hj). Suppose M→∞, hM→0, and
```
M ≥ [(κ+1)/a+δ] log(1/h),       δ>0 fixed.
```
Then the sup residual of the equally spaced M-bank is
```
Θ(h^(κ+1) M^(κ−3/2)).
```
This differs both from the preceding Gamma exponential and from the fixed-h inverse square. The condition κ<1/2 is for the matched uniform-bank claim; the single-mode and general upper estimates below do not require it.

## Exact sampled Mellin formula

Let u=κ+1 and t=2πk/log B>0. Apply Poisson summation to x^(κ−it) exp(−x) on x>0, extended by zero. It is continuous at zero and its Fourier transform is Γ(u−it)(1+2πiξ)^(−u+it), by the Gamma integral. Both the sampled series and the dual series converge absolutely for each t because u>1. Thus the unnormalized centered coefficient (including the mesh factor h) is exactly
```
Γ(u−it) Σ_(m∈Z) (1+2πim/h)^(−u+it).
```
At t=0 this is Γ(u)[1+O(h^u)], the normalizing denominator. Use principal logarithms.

The zero frequency in the Poisson sum is the Gamma term. For negative m, factor 1−2πim/h = (−2πim/h)(1+i h/(2πm)), taking m>0 on the right. When h(1+t)→0 the correction from the second factor is O(h(1+t)/m), uniformly over m. Therefore the negative-frequency contribution, before the common Gamma factor, is a common complex factor of modulus (h/(2π))^u exp(πt/2) times
```
ζ(u−it)+O(h(1+t)).
```
The positive-frequency contribution is smaller by O(exp(−πt)) relative to this common-factor modulus. The [Euler product](https://dlmf.nist.gov/25.2.E11) gives |ζ(u−it)|≥1/ζ(u) for u>1, as well as the ordinary upper bound ζ(u). Hence the discrete contribution really has modulus comparable to h^u t^(u−1/2) when t→∞ and ht→0. Its independent Gamma partner has modulus comparable to t^(u−1/2) exp(−πt/2), by [vertical-line Stirling](https://dlmf.nist.gov/5.11.E9). The displayed condition on M makes the Gamma term negligible at k=M. The tube transfer |P̂(M)|≈M^−2 then gives the stated lower bound from that one surviving mode. No zeta zero estimate enters: the Euler product is used strictly to the right of one.

## Why the higher bank harmonics do not swamp that mode

Uniformly in t≥1 and small positive h, the negative-frequency sum in absolute value, after the Gamma prefactor, is bounded by
```
C h^u t^(u−1/2) Σ_(m≥1) m^(−u) exp(−c ht/m)
 ≤ C h^u t^(u−1/2) (1+ht)^(−κ).
```
The exponential comes from the angle correction arctan(h/(2πm)); the series bound follows by a dyadic split at m≈1+ht. Positive frequencies obey the same bound or better. After multiplying by the tube transfer, their contribution at k is at most C h^(κ+1) k^(κ−3/2) for k≤1/h, and C h k^(−3/2) beyond 1/h. The equally spaced bank retains only k=jM. When κ<1/2, the first range sums to O(h^(κ+1) M^(κ−3/2)); the second sums to O(h^(3/2)/M), smaller by the factor (hM)^(1/2−κ). The Gamma contribution is exponentially decreasing and remains negligible. This proves the matched order, including the frequencies beyond the scale at which a one-mode small-mesh expansion would cease to apply.

At κ=1/2 the same proof gives a logarithm between the upper bound and first-mode lower bound. For κ>1/2 its discrete upper estimate is O(h^(3/2)/M) in this regime, which need not match the first mode. The result describes the limiting marked quota profile at fixed h and M and then a joint limit of those profiles; it does not exchange the parameter limit with the finite-label Pell coupling or prove an unrestricted #367 bound.
