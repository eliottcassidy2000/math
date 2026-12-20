# Finite tangent cells have a calibrated kernel skew

[Euler's positive cell kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md) converges to a symmetric quadratic density. Its first finite-size correction is antisymmetric, so it does not change the mass at order n^−2, but it moves the kernel's center of mass. Keeping that skew together with the exact switch displacement gives the fourth-order signed weighted tail at tangent totals.

Let n=k+1/2 for the cell [sk,s(k+1)], and define
```
u=U/s−k,  w=u−1/2,  b=min(u,1−u),  H(U)=MU−G(U),
α=−s²Δ''(s)/2,  η=sΔ'''(s)/(3Δ''(s)),  θ=s²Δ''''(s)/(12Δ''(s)),
C=−(1+η)/8.
```
Then the normalized density of H(s(k+u)) du is, in L¹ on the cell,
```
12 b² + (12/n) sign(1/2−u) [b²/2 + η b³] + O_L¹(n^−2).
```
In particular the normalized kernel mean is
```
1/2 − [1/16+3η/80]/n + O(n^−2).
```
The density expansion is claimed in L¹, not uniformly through the shrinking shifted-switch strip.

For higher precision set
```
B = 1/48 + η/32 + θ/80 − C²,
L₁ = −1/192 − η/320.
```
The three unnormalized moments needed for smooth testing are
```
∫ H du       = α[1/(12n)+B/n³+O(n^−4)],
∫ w H du     = α[L₁/n²+O(n^−3)],
∫ w² H du    = α[1/(480n)+O(n^−2)].
```

## The switching strip pays an exact triangular area

Before switching, the active count is k. Taylor-expand MU−kΔ(U/k) at s. Its first three terms divided by α are
```
u²/n + (u²/2+ηu³)/n² + (u²/4+ηu³+θu⁴)/n³ .
```
After switching, put b=1−u: the second term reverses sign and the other two have the same form with b. Using the nominal split u=1/2, integrate termwise. The second term is odd about the midpoint, and the cubic-order mass coefficient before correcting the split is 1/48+η/32+θ/80. The moment L₁ follows by integrating w times the odd term, and the symmetric second moment is the previously identified 1/40 after normalization.

The actual switch is at 1/2+C/n+O(n^−3) by [the exact rounding law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). The true H is the smaller of the two branch costs. At leading order their difference is a line of slope 2α/n crossing at the actual switch. Correcting the nominal choice on the strip therefore subtracts the triangular area α C²/n³+O(n^−4). It changes neither of the stated leading centered moments.

## Fourth-order signed weighted tail

Let μ=dG' and D=sk be an exact tangent total. For fixed p>0 the tail identity from [the exact cell barycenter](https://github.com/eliottcassidy2000/math/blob/191795133128382289b0b90ea9b2e4d3b305d68f/research/gilbreath-tangent-cell-exact-barycenter.md) gives, with A=−sΔ''(s),
```
∫_(D,∞) U^(−p) μ(dU)
 = −(A s^(−p)/2) p(p+1) [
       k^(−p−2)/(12(p+2))
       + { B_p/(p+4) − (p+3)/288 } k^(−p−4)
       + O_p(k^(−p−5)) ],
B_p = B − (p+2)L₁ + (p+2)(p+3)/960.
```
To obtain it, expand U^(−p−2) about the cell center s n using the three moments above. The per-cell answer is −α s^(−p−1)p(p+1)[n^(−p−3)/12+B_p n^(−p−5)+O(n^(−p−6))]. Then sum from midpoint k+1/2 using [the centered midpoint-tail formula](https://github.com/eliottcassidy2000/math/blob/617eacf58c2b55b50696d423afa034a6d7cc74f7/research/euler-gilbreath-tangent-ledger-second-order.md), which contributes the explicit minus (p+3)/288. In particular there is no third-order signed term at the tangent totals. Dropping the shifted switch would give the wrong fourth-order coefficient.

The [finite count rounding](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) supplies the marked strip, the [weighted broadcast comparison](https://github.com/eliottcassidy2000/math/blob/3e462ccae1c6b613285598c7ad05564a9d14b85f/research/broadcast-two-read-common-contrast-exact-tv.md) supplies an analogous comparison between separately weighted decisions, and the [gluing-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes alignment of a common frame from cancellation of the remaining integral defect. This is the Gaussian atlas only.
