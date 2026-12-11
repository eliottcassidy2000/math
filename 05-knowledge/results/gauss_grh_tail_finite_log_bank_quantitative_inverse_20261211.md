# A finite log bank recovers the fixed Dirichlet-window tail at square-root accuracy

Take the fixed-profile continuum area A from [Ramanujan's Mellin inversion](ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md), and write a(t)=A(e^t), ρ(t)=e^t∫_(e^t)^∞w(y)dy. The transfer law is a=K*ρ, with K(t)=½log|(1+e^t)/(1−e^t)|, mass π²/4, and Fourier multiplier π tanh(πξ/2)/(2ξ). Assume w≥0 and 0≤ρ≤M. For any fixed log center t₀, half-width D≥2, target constant c in [0,M], and 0<ε≤1, let δ bound |a(t)−(π²/4)c| throughout |t−t₀|≤D. Then

    |ρ(t₀)−c| ≤ C [M ε + δ/ε + M e^(−2D)].

C is absolute after choosing any one pair of smooth unit-mass one-sided bumps. Thus ε≈sqrt(δ/M) gives square-root accuracy with an exponentially small cost for unsampled distant logarithmic centers. In particular c can be 4a(t₀)/π², turning the theorem into a test of local flatness rather than presuming a limiting coefficient.

## The inverse need not use the entire line of observations

Choose a nonnegative unit-mass smooth bump φ supported on either [0,ε] or [−ε,0], rescaled from a fixed bump. The inverse Fourier multiplier is 2ξ coth(πξ/2)/π. Use the [coth partial fraction identity, DLMF 4.36.3](https://dlmf.nist.gov/4.36.E3). With κ_n(x)=n exp(−2n|x|), the inverse of φ is the actual L¹ kernel

    Q_φ = (4/π²)φ + (8/π²) Σ_(n≥1) (φ−κ_n*φ).

Indeed κ_n has mass one and Fourier multiplier (2n)²/((2n)²+ξ²). Evenness and Taylor's integral remainder give ||φ−κ_n*φ||₁≤||φ″||₁/(4n²), and the trivial bound is 2. Since ||φ″||₁=O(ε^−2), splitting at n≈1/ε yields ||Q_φ||₁=O(1/ε). Outside |x|≤D the bump is zero, and each convolution tail has integral ≤exp(−2n(D−ε)). Thus the outside norm is O(exp(−2D)), independent of ε≤1 and D≥2. The series converges in L¹, so Fourier uniqueness gives Q_φ*K=φ.

It follows that |(φ*ρ)(t₀)−c|≤O(δ/ε+M e^(−2D)), applying Q_φ to the local area band and the known global bound on ρ elsewhere. Since the original tail integral decreases with its argument, ρ(t₀+u)≤e^ερ(t₀) for 0≤u≤ε and ρ(t₀+u)≥e^−ερ(t₀) for −ε≤u≤0. Applying the two opposite bumps traps ρ(t₀), with an additional O(Mε) loss. This is the quantitative step absent from a bare Wiener-density argument.

## Finite observations and sharpness

The local band need only be checked on a finite log mesh. For mesh spacing at most h≤1/2 including endpoints, enlarge δ by O(M h log(e/h)): ||K(·+h)−K||₁=O(h log(e/h)), found by integrating directly near the logarithmic singularity and using |K′(x)|=O(1/|x|) up to distance one and exponential decay beyond. Errors in individual readings add to δ. In particular the [fixed-profile two-boundary sampling theorem](ramanujan_grh_sampled_center_area_two_boundary_error_20261211.md) supplies these mesh readings from actual Dirichlet zero ordinates after its displayed gamma/pole correction. At maximum scaled center exp(t₀+D), its sampling error contributes O(L²[1+log(1/L)+Σ p_χ log q_χ+t₀+D]) for t₀+D≥0. This application does not use GRH or interchange the profile infimum with sampling.

The square-root exponent cannot be improved for just the envelope and monotone-tail assumptions, even with large log bands. For t≥0 take ρ(t)=2+η sin(t/η), with 0<η<1; for t<0 set ρ(t)=2e^t. Then e^−tρ(t) is continuous and nonincreasing (for t>0 its derivative has the sign of cos(t/η)−ρ(t)<0), so it comes from a nonnegative tail density bounded on compact y-intervals. The oscillation has size η, while its area signal has size η K̂(1/η)=O(η²). Replacing the negative half of the sinusoidal profile by the stated extension changes a(t) by O(e^−t) for t≥1. Deep log bands can therefore have area uncertainty O(η²) and tail uncertainty η. This sharpness example is for the abstract positive-tail class, not for the special optimizer. In particular the result neither proves the optimizer's tail coefficient exists nor supplies a signed zero test.

## Scalar replay

The partial fraction tail is bounded by ξ²/(4N) before its constant factor. This checks the inverse normalization at several frequencies using only a finite sum.

```js
for(const x of [0,1/4,1,3,7,20]){
 const N=100000;
 let v=4/Math.PI**2;
 for(let n=1;n<=N;n++)v+=8/Math.PI**2*x*x/(x*x+4*n*n);
 const exact=x?2*x/(Math.PI*Math.tanh(Math.PI*x/2)):4/Math.PI**2;
 const err=2*x*x/(Math.PI**2*N);
 if(exact<v-1e-10||exact>v+err+1e-10)throw Error(x);
}
```
