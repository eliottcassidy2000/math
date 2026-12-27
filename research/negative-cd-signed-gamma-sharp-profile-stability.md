# Sharp square-root stability of the signed Gamma moment optimizer

**Proved.** This strengthens the local cubic-root deficit-to-profile estimate by a weighted reproducing kernel. It also controls marked complex zeros and gives exactly sharp leakage order at the optimal nodes. The source of the norm and the frequency/physical split is [the exact Jacobi signed quadrature](https://github.com/eliottcassidy2000/math/commit/d46633109bb483f53773c229b4af046057ef97f4). This is an endpoint-observer theorem, not a prime or Collatz estimate.

For fixed 1≤n<3/2 let s=3−2n∈(0,1], f=f(n)≤0, and use θ with t=sin²(θ/2). The even real trigonometric polynomial Q of degree≤m has |Q|≤1. The Gamma functional is
```
L(Q)=f Q(0)+∫[Q(θ)−Q(0)] dW(θ),
dW(θ)=sin(|θ|/2)^(−1−s)dθ/(2π),  −π<θ≤π.
```
The norm V_m is attained at negative sign by Q_* =2|U_m|²−1, where U_m=Σ_(j=0)^m u_j exp(ijθ), u is the beta-binomial probability with parameter λ=n−1, with two endpoint masses at n=1. Put d_k=∫(1−cos kθ)dW and E_m=Σ u_i u_j d_|i−j|. The constant potential is E_m at every grid index. Thus V_m=2E_m−f and E_m−f=−K_m is positive and asymptotic to a positive constant times m^s.

## 1. Exact deficit identity

By Fejér–Riesz factor (1+Q)/2=|A|² with A=Σ_(j=0)^m a_j exp(ijθ), allowing complex coefficients. Set B=A−A(0)U_m. It has B(0)=0. The D-energy of B equals −∫|B|²dW by symmetry and the zero mass. The cross term with U_m vanishes by constant potential. Therefore
```
Δ := V_m+L(Q)
Δ/2 = (E_m−f)(1−|A(0)|²)+∫|B|²dW.
```
For a near-maximizer in absolute value, negate Q if necessary. The identity applies to every spectral factor and gives both 1−|A(0)|²≤C_n Δ/m^s and ||B||²_(L²(W))≤Δ/2.

## 2. Weighted reproduction, including complex angles and derivatives

Let F_M(θ)=M^(-1)(sin(Mθ/2)/sin(θ/2))² be the Laurent Fejér kernel by analytic continuation. The trigonometric polynomial K_m=2F_(2m)−F_m has Fourier multiplier 1 for every |k|≤m. Hence for real or complex z,
```
B(z) = ∫ B(φ) K_m(z−φ) dφ/(2π).
```
For fixed U≥1 and |Im z|≤U/m, letting d be circular distance between Re z and φ, the sine formula and the coefficient bound at d≤1/m give
```
|K_m(z−φ)| ≤ C_U m (1+md)^(-2).
```
Indeed the sine numerator is bounded by a constant depending on U, and away from zero the denominator has absolute value at least |sin((Re z−φ)/2)|; within 1/m the coefficient sum is O_U(m). The derivative of each fixed order j has the analogous bound C_(U,j)m^(j+1)(1+md)^(-2), either by differentiating the sine quotient or using Cauchy's estimate at radius 1/m in the complex bound.

Weighted Cauchy–Schwarz gives
```
|B(z)|² ≤ ||B||²_(L²(W)) · ∫ |K_m(z−φ)|² sin(|φ|/2)^(1+s) dφ/(2π).
```
If |Re z|≤U/m then sin(|φ|/2)≤C_U(1+md)/m by the circular triangle inequality. Change variable md to get the integral bound
```
C_U m^(-s) ∫_0^∞ (1+v)^(−3+s)dv ≤ C_(U,s)m^(-s).
```
The exponent is integrable even at s=1. For a general real θ the same proof gives the factor (1+m dist(θ,0))^(1+s) on the right. Thus, with ε=Δ/m^s,
```
sup_(|w|≤U) |B(w/m)| ≤ C_(U,n) sqrt(ε),
sup_(|w|≤U) |(d/dw)^j B(w/m)| ≤ C_(U,n,j) sqrt(ε).
```
The general real angle estimate is |B(θ)|≤C_n sqrt(ε)(1+m dist(θ,0))^((1+s)/2); it can also be capped by 2. Since B(0)=0, the local estimate has an additional min(1,|w|) factor via the derivative bound.

Choose the constant phase of A so that A(0)≥0. For ε sufficiently small the exact identity gives A(0)=1−O_n(ε). Hence on every fixed complex w-disk, A(w/m)−U_m(w/m)=O_(U,n)(sqrt ε), with all fixed derivatives in w. The squared-modulus profile on the real axis obeys
```
sup_(|u|≤U) |Q(u/m)−Q_*(u/m)| ≤ C_(U,n) sqrt ε.
```
At any exact optimal zero in that window U_m(u_j/m)=0 one instead has Q(u_j/m)+1=2|B(u_j/m)|²=O_(U,n)(ε). This is quadratic notch leakage, not a claim about the inverse signed measure of an arbitrary near-optimal dual.

## 3. Limiting beta profile and marked zeros

For λ>0, with X~Beta(λ,λ), the exact identity
```
U_m(w/m)=E[(1−X+X exp(iw/m))^m]
```
converges to Φ(w)=E exp(iwX) with O_U(1/m) error on each fixed complex disk. Indeed the logarithm expansion of each base is uniform for X∈[0,1] and bounded w. At λ=0 use the equal mixture of X=0 and X=1; the formula is exact. The phase-normalized factor therefore converges locally with error O_(U,n)(sqrt ε+1/m), as do fixed derivatives. The limiting dual is 2|Φ(u)|²−1; compact local convergence and its derivatives are quantitatively stable.

Every fixed simple zero w_0 of Φ is retained as exactly one complex zero of the near-optimal rescaled factor within O_(w_0,n)(sqrt ε+1/m), once this quantity is small enough. On a small disk about w_0, |Φ(w)|≥c|w−w_0| by simplicity. Rouché on a circle with radius a sufficiently large constant times the uniform error proves the result. The derivative at that zero also converges at the same rate by Cauchy and local Lipschitz continuity. Real-valued exact duals need not imply arbitrary near-optimal factors' zeros stay on the real axis; a narrow complex disk is the correct retained mark. The centered symmetric beta transform has simple nonzero real zeros from its order-(λ−1/2) Bessel equation, or the theorem can be applied to any verified simple zero without this identification.

## 4. The square-root profile and linear-in-deficit notch orders are sharp

Let j=floor(m/2) and V(θ)=exp(ijθ); choose 0<δ<1 and set A_δ=(1−δ)U_m+δV, Q_δ=2|A_δ|²−1. These are admissible since A_δ has positive probability coefficients, and A_δ(0)=1. The zero-mass residual is δ(V−U_m). The exact constant potential gives the D-energy of V−U_m as 0+E_m−2E_m=−E_m. Hence
```
Δ(Q_δ)=2δ² E_m,
Q_δ(θ_j)+1=2δ² at EVERY exact optimal zero θ_j.
```
For a fixed sufficiently small positive u, write Φ(u)=exp(iu/2)h(u) with 0<h(u)<1 (nondegenerate symmetric beta, also the endpoint mixture). As m grows, V(u/m)→exp(iu/2) and U_m(u/m)→Φ(u), so
```
Q_δ(u/m)−Q_*(u/m)
 = 4δ Re(conj(U_m)(V−U_m)) + 2δ² |V−U_m|²
 = (4h(u)(1−h(u))+o_m(1))δ + O(δ²).
```
Since E_m/m^s tends to a positive constant, the profile difference is bounded below by a positive multiple of sqrt(Δ/m^s) for all large m and sufficiently small δ. Exactly linear normalized-deficit leakage at optimal zeros is also attained. These are explicit admissible witnesses, not estimates on a hypothetical optimizer.

## Archive bridge

The [finite positive BSD Fejér guard stability](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/lagrange-bsd-moving-band-positive-guard-stability.md) has a Euclidean zero-mass coefficient decomposition and pointwise square-root estimate. The [continuous positive-window guard](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/euclid-bsd-positive-window-continuous-guard-stability.md) proves the sharp square-root exponent in a different area functional. [Exact boundary profile fibers](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/shannon-bsd-fejer-boundary-profile-exact-alias-dimension-and-envelope.md) distinguish fixed-grid and off-grid information. Here the inner product is singular at the marked endpoint, so one must localize the reproducing kernel at the physical scale 1/m; the usual unweighted global Cauchy–Schwarz loses the exponent. This establishes robust spectral readout of named roots, not robustness or uniqueness of all near-minimal physical signed measures.