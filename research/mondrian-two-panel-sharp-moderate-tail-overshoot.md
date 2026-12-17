# Sharp moderate tails: exponential excess and Gaussian arm noise

The [moderate-deviation principle](https://github.com/eliottcassidy2000/math/blob/b6bff4b43ff01bf34dd3ba8a10705e69945f4570/research/mondrian-two-panel-moderate-deviation-arm-cost.md) determines the log probability and first-order conditional arm displacement. A smaller moderate window permits the prefactor and both residual fluctuations for the **actual optimal square**.

Take fixed x>0 and b=b_k→∞ with b=o(k^(1/6)). For uniform integer N in [2^k,2^(k+1)), define
```
D = d_N−N/5+k/5,        J = a_N−2N/5−k/10,
σ² = 3/125,             τ² = 1/10.
```
Choose either arm of any minimizing square in the same two-panel grammar. Then
```
P[D ≥ x b√k]  ~  σ/(x b sqrt(2π)) · exp(−x² b²/(2σ²)).
```
Conditioned on that event, the following pair converges jointly:
```
( b(D−x b√k)/√k , (J+D/2)/√k )
    →  Exp(rate x/σ²)  ×  Normal(0,τ²),   independently.
```
Both optimal arms give the same limiting residual, even without selecting a canonical minimizer. This is an overshoot law at scale √k/b, not a unit-scale claim.

## The tilted counter

Let (D₀,J₀) be the linear image of the two centered divider counters from the [joint local theorem](https://github.com/eliottcassidy2000/math/blob/78008793b2c6f9bac7b0150678869f31a6c3845c/research/mondrian-two-panel-joint-mesoscopic-local-law.md), and put S₀=J₀+D₀/2. The stationary covariance of (D₀,S₀) is diagonal, with entries σ² and τ². The diagonalization follows from Cov(D₀,J₀)=−σ²/2.

Tilt the law by exp(t D₀), t=(x/σ²)b/√k. Its log normalization is
```
k σ² t²/2 + O(k t³) + O(t).
```
For the allowed b, the cubic error is o(1). The Perron tilted center for D₀ is x b√k+O(b²), and the center for S₀ is O(b²), because the mixed first derivative in t is zero. The first shift is o(√k/b), and the second is o(√k).

Under this tilt there is a joint uniform lattice local limit on the central scale √k. Here is the precise transfer of the proof: conjugate the real tilted transition matrix by its positive right Perron vector and divide by its leading eigenvalue to make it stochastic. This preserves edge support, so the same loop and three-cycle force the only unit Fourier resonance to be the trivial character. On the compact complement of a fixed neighborhood the spectral gap is uniform for t near 0; in the neighborhood the analytic Hessian tends to diag(σ²,τ²). The fixed endpoint weights tend to one and do not affect the leading factor. The one-dimensional version yields a uniform O(k^−1/2) bound for individual D₀ atoms on its fixed lattice.

Changing back from the tilted law at D₀=x b√k+r√k/b supplies a factor
```
exp(−x² b²/(2σ²)+o(1)) · exp(−(x/σ²)r).
```
For bounded nonnegative r, the tilted local measure in the first coordinate, per dr, tends after multiplication by b to 1/(σ sqrt(2π)); for the second coordinate divided by √k it is the independent centered Gaussian of variance τ². This follows by summing the tilted local limits over rectangles: both physical lengths √k/b and √k tend to infinity, so the covolume cancels. For normalization, the one-dimensional tilted atom bound gives contribution O(exp(−xR/σ²)/b) beyond r=R, before multiplying by the common exponential. Integrating r≥0 gives the indicated prefactor and the conditional product law. Tightness in the second coordinate follows from the normalization and the convergence on bounded rectangles.

## Transfer with relative, not merely logarithmic, accuracy

Use h=ceil(C(b²+log₂(k+2))) with C large enough for the chosen x. Exclude q=floor(N/5) within C₀ k of a multiple of 2^h, and v₂(N)>h. The excluded probability O(k·2^(-h)+k·2^(-k)) is little-o of the displayed tail. On the remainder, the exact spine ledgers and the feasible balancing construction give
```
D = D₀ + O(h),     J = J₀ + O(h)
```
uniformly for all minimizing arms. Now h=o(√k/b), unlike a mere o(b√k) deviation-scale estimate. Thus shifting the threshold by the geometric error changes the limiting excess by o(1), so the relative tail and conditional laws pass through the sandwich. The centered outer-spine fluctuation is minus the sum of the inner-arm fluctuations: its residual relative to the cost is the negative of twice the same Gaussian, not a sum of two independent Gaussians.

Three archive moves from the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) are used literally here: keep the marked phase at the scale of the actual error (A10), retain the joint read rather than the marginal pass rates (B02), and preserve the conditional endpoint budget (C15). Here the precision required by the final comparison is √k/b, which is smaller than the moderate displacement b√k.