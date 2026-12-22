# A thick set of Chebyshev sign changes gives a power saving in the carry length

For some absolute ε>0 the unrestricted integer marked carry length satisfies
```
L_min(r) ≤ C* r³ + O(r^(3−ε)),   C*=4 log(17)/(π² log(81/64)).
```
This strengthens the [logarithmic rate](https://github.com/eliottcassidy2000/math/blob/122b212d673ed40d221488d0e17a0ea36748a84d/research/hadamard-principia-quantified-chebyshev-sign-slack.md), but gives no quadratic upper error and no pinned-phase witness.

Use the averaged dilated sign profile u(x) from [the exact-leading-constant proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md), with n=r+1, dilation t uniform on [1−η,1], and θ(x)=2 arcsin √x. Work with η→0 and nη→∞. Its strong slack set is where 1−|u(x)|≥c, for a fixed small absolute c>0. In θ coordinates, reflect the set from [0,π] to [−π,0] and extend periodically. We show it is (c₁η,A/n)-thick for absolute A and c₁>0: every interval of length A/n contains at least c₁η A/n of it.

## The intermediate sign switches are an observation set

Hadamard's bulk argument already puts every θ≥B/(nη) in the strong slack set, for sufficiently large absolute B: if x≤1−η/2, restrict t to [1−η/4,1] and note the phase speed n√x/(t√(t−x)) has bounded ratio there and crosses several whole periods; above that x-cut at least half the t interval gives zero. This is uniform also when η varies as above.

For the remaining angles do not stop with the first switch. The k-th undilated sign boundary is X_k=sin²(kπ/(2n)). Put t₀=1−η/2, and take all 1≤k≤ceil(2B/(πη)). For fixed sufficiently small d>0 depending only on B, the band
```
(t₀−dη)X_k ≤ x ≤ (t₀+dη)X_k
```
is in the strong slack set. To check it, use the two t subintervals t₀±[2dη,3dη]. Then x/t lies on opposite sides of X_k. Since k=O(1/η)=o(n), all these x are small. The derivative with respect to v of n θ(v X_k) for v near one is O(k). Thus the phase deviation from kπ is O(k dη) and can be kept below π/2 by making d small, so the two intervals contribute opposite signs, each on fraction d of the original dilation range. This proves 1−|u|≥2d on the bands.

Changing to θ, each band's length is ≥c₂η k/n≥c₂η/n, by the mean value theorem. The centers θ(t₀ X_k)=2 arcsin(√t₀ sin(kπ/(2n))) have successive gaps at most π/n, since the derivative of 2 arcsin(√t₀ sin(v/2)) is at most one on v∈[0,π]. Their first gap from zero is at most π/n and the last center reaches beyond B/(nη), as θ(t₀ X_k)/(kπ/n)→1 uniformly on this short list. With reflection at zero and full bulk at the other end this proves the thickness assertion, e.g. with A=10π after adjusting c₁. One can keep only a centered subinterval of width c₂η/n in each band.

## Use the angular Jacobian inside the observable

For a degree-<r test p, let f(θ)=sin θ·p((1−cos θ)/2). This is a trigonometric polynomial of degree ≤r, and its L¹ norm on [0,π] equals 2∫₀¹|p|. The sine factor exactly absorbs the Jacobian; using the bare test p would measure the wrong norm. On the full circle both its absolute value and the reflected slack set are even. Apply [Egidi–Veselić, Theorem 2.1, one Fourier interval, p=1](https://arxiv.org/abs/1609.07020). Its inverse observation cost is at most (C/γ)^(C(1+a b)), for thickness (γ,a) and Fourier interval length b. Here γ=c₁η, a=A/n, b≤2r, so the exponent is an absolute constant. Restricting back to [0,π] gives
```
∫₀¹ (1−|u|)|p| ≥ c₃ η^M ∫₀¹ |p|
```
for some fixed M≥1. It is the distributed sign bands, not the small neighborhood of the first root alone, that give this polynomial bound.

Take η=r^(−1/(4M)) and retain the sharp proof's smoothing window ceil(√r). Its grid and smoothing errors are O(r^(−1/2)), and the quotient rounding error is exponentially small relative to b=17^r. The new slack is at least c₃r^(−1/4), so the same separation and integer lift hold on N=ceil(C*(1+3η)r³), with ε=1/(4M). No dependence on a shrinking spectral bandwidth or a pinned phase is assumed.
