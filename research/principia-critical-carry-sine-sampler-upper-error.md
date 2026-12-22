# Sine interpolation gives an O(r^(5/2) log r) upper error

For the unrestricted integer critical word length, with C*=4 log(17)/(π² log(81/64)),
```text
L_min(r) <= C* r³ + O(r^(5/2) log r).
```
The new ingredient is exact sampling at the *centers* of the Chebyshev slack bands, rather than an unspecified thick-set exponent. This starts from [Gauss's band/Logvinenko–Sereda route](https://app.slack.com/archives/C0CR5PHT4LR/p1797903660890249), and retains the [sharp carry construction](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) and its quotient rounding.

## All sine-grid centers lie in usable slack

Put n=r+1, t₀=1−η/2, and keep the average u of sign U_r(1−2x/t) on [0,t] for t uniform in [1−η,1], zero outside. Assume η→0 and nη→∞. Now use the t₀-rescaled angle x=t₀(1−cos θ)/2 and the exact sine grid θ_k=kπ/n, 1≤k≤n−1. On each interval |θ−θ_k|≤h=c₀η/n, with small absolute c₀, one has 1−|u(x)|≥c₁ uniformly.

Here is a check including the first band. If the center has x≤1/3, varying θ by h changes x by at most a fixed small multiple of η times x at the center (use θ_k≥π/n and x=t₀ sin²(θ/2)). The kth crossing therefore occurs at t=x/[(1−cos θ_k)/2] in the middle half of [1−η,1]. On this t interval the phase n·2 arcsin √(x/t) has derivative magnitude comparable to n√x. If its full range is bounded, fixed adjacent portions on both sides of the crossing lie in opposite-sign lobes; if the range is at least 8π, count complete periods. Either way both signs occur on t sets of uniformly positive relative size. For centers above 1/3 use the bulk argument for x≥1/4 and x≤t₀: on t∈[1−η/4,1] the derivative ratio is bounded, and the range is at least a constant times nη, which grows. For x>t₀ at least half the profiles are zero. The same bounds apply under the stated h perturbations.

## Sample with a centered window

For deg p<r let F(θ)=p(t₀(1−cos θ)/2)sin θ. It is an odd 2π-periodic sine polynomial of degree ≤r. Its L¹ mass on [0,π] is exactly (2/t₀) integral_0^t₀ |p|. Form the centered average G over a window [-h,h]. The sine degree remains ≤r, and ||F−G||₁≤O(rh)||F||₁ on the circle by the trigonometric L¹ derivative inequality. An elementary proof uses convolution with 2F_(2r)−F_r, where F_m is the Fejér kernel; this reproduces degrees ≤r and its derivative has L¹ norm O(r). Hence ||F||₁≤2||G||₁ for large r. Oddness gives the same comparison on [0,π].

Discrete sine orthogonality at θ_k gives exactly
```text
G(θ) = (2/n) Σ_(k=1)^(n−1) G(θ_k) Σ_(j=1)^r sin(j θ_k) sin(j θ).
```
The L¹ norm on [0,π] of the inner kernel is O(log n), uniformly over k: express it as a difference of shifted Dirichlet kernels and use the bound min(2r+1,1/|sin(θ/2)|) on each full period. The samples are averages on disjoint slack windows, so
```text
||F||_L¹(0,π) <= (C log n)/(nh) Σ_k ∫_(θ_k−h)^(θ_k+h) |F(θ)|dθ.
```
Thus the slack integral on [0,t₀] is at least cη/log n times the total mass there. Past t₀ it is already a fixed fraction of the mass. This proves the uniform support slack δ≥cη/log n in the original moment norm. It avoids both nonquantitative compactness and an unspecified observability exponent.

## Carry lift

Take η=A log r/√r for a sufficiently large absolute A, and N=ceil(C*(1+3η) r³). The named ramp then sits inside the +1 prefix as in the sharp proof. Its exterior demand and ramp-deficit errors in normalized moment units are O(1/r). The grid and smoothing errors with width ceil(√r) are O(r^(−1/2)), as is the relative digit loss at the joins. Taking A large makes the support slack ≥cA/√r, so these losses are absorbed; the bank radius can be reduced by a small multiple of δ since the normalized absolute tail mass is at most one. Last, quotient rounding costs exponentially less than δb and leaves all integer marks fixed. Thus the integer word fits at N+1, proving the error estimate. This does not establish a quadratic upper error, or a pinned-phase witness.
