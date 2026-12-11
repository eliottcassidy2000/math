# A curved halfspace changes the mixed prime tail from two hard directions to one

**Consequence of Riemann’s bounded-frequency arithmetic comparison and interface estimates.** Use the [merged three-state setup](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md) and [bivariate hard-tail input](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md). Thus p is uniform among the interval primes p=5 mod 8, z=o(log log X), (1−z_F/z)log z→λ<∞, the tilt is t=(z+z_F,z), and m=∇K(t) is the exact model mean for V=(F,R). Do not replace these by approximate means. This note changes the event, not the arithmetic-transfer range.

Set
```
 Y_i=t_i(V_i−m_i),   S=Y_F+Y_R,   T=(Y_F−Y_R)/sqrt(z).
```
Under the tilted normal scaling Y/sqrt(z) has covariance limit C=DΣD, D=diag(2,1). Let a=(1,1), b=(1,−1), and define
```
 v = aᵀCa,
 η² = bᵀCb − (aᵀCb)²/v  > 0 .
```
Here v is the normal variance for S/sqrt(z), and η² is the tangent variance conditioned on zero normal displacement. For every fixed continuous g: R→[0,∞), the following soft-tangent hard-normal tail holds:
```
 Prob_X[S ≥ g(T)] ~ exp(K(t)−t·m) / sqrt(2π z v)
                          · E[exp(−g(G))],    G ~ N(0,η²).
```
Under this event the **normal excess S−g(T)** tends to a mean-one exponential, independently of the tangent variable T. The latter has limiting density proportional to exp(−g(u)) times its N(0,η²) density. In particular the prefactor has a single hard dimension (z^−1/2), unlike the coordinatewise positive quadrant (z^−1). The weighted sum here is aligned with the existing tilt; the assertion does not apply to an arbitrary unaligned linear combination.

## One microscopic frequency, one normal frequency

Let E_t denote the arithmetic tilt normalized at its actual moment. Write φ_z(ω) for its characteristic function of Y. The bounded-frequency comparison, the normal limit, and the two-region damping estimates are from Riemann's proof. Fix a real θ and integrate a Schwartz test f(S) whose Fourier transform is compactly supported. For the expectation with multiplier exp(iθT), the vector frequency in φ_z is ω=ξa+θb/sqrt(z). Only ξ=O(1/sqrt(z)) contributes after Fourier inversion. Indeed, on the near-origin box the model bound is exp(−cz|ω|²). Outside it in any compact box, the two-subband estimate is exp(−c′z/log⁴z). The uniform O_A(z^−A) arithmetic comparison can be integrated on the same box. Set ξ=u/sqrt(z). The limiting characteristic function in (u,θ) is exp(−(ua+θb)ᵀC(ua+θb)/2). Since a and b are orthogonal, the near-origin bounds give an integrable Gaussian in u regardless of the fixed θ. Gaussian integration therefore yields
```
 sqrt(z) E_t[f(S) exp(iθT)]
    → [∫ f(s) ds] / sqrt(2π v) · exp(−η² θ²/2).
```
The integral is the joint normal density at zero in the hard direction, Fourier transformed in the other. It gives a Schur complement, not the marginal tangent variance bᵀCb.

A translated squared-sinc majorant gives a uniform O(z^−1/2) bound on tilted mass in every translated unit interval of S. This follows by integrating φ_z(ξa), with compact frequency support, using the same damping. Thus the displayed limit extends to compact smooth f by Schwartz approximation and summing interval bounds. Approximate the discontinuity at S=0 by compact smooth upper and lower cutoffs: the limit at θ=0 assigns at most O(δ) to [−δ,δ], and bounds the approximation error at all θ by that same tilted mass. Exponential decay in S>0 and the uniform interval bound allow truncation at a large constant. In particular the finite positive measures
```
 sqrt(z) exp(−S) 1_(S≥0) dProb_t(S,T)
```
have convergent characteristic functions in both variables, by applying the same argument to f(s)=exp((iξ−1)s)1_(s≥0). Their masses tend to 1/sqrt(2πv). Normalizing and applying the characteristic-function convergence theorem gives weak convergence to the product of a mean-one exponential and N(0,η²). This also proves tightness in the tangent coordinate; one need not extend the microscopic Fourier damping to an expanding tangential box.

## Curvature and the exact constant at a merged front

Undo the tilt. Because g≥0, the new event is a subset of S≥0. Its boundary has zero probability under the limiting product measure (conditional on every tangent value the exponential is continuous). Conditioning the limit on S≥g(T) costs E[exp(−g(G))], and exponential memorylessness yields the independent residual S−g(T). Riemann's moment comparison replaces the actual tilted normalizer by exp K(t), with relative error o(1).

For a parabola g(u)=κu², κ≥0, the factor is (1+2κη²)^−1/2 and the conditioned tangent remains normal with variance η²/(1+2κη²). At λ=0 Riemann gives Σ=((1+J)/2,−J;−J,2J), J=4π/(9√3)−1/3. Here v=2 and η²=8J. Hence the prefactor is explicitly
```
               1 / [2 sqrt(π z) sqrt(1+16κ J)].
```
No spherical symmetry is assumed: the normal and tangent are correlated before this conditioning, with limiting covariance aᵀCb=2 at λ=0. The factor changes with curvature even though the exponential rate stays at the same saddle.


## Exact normal and tangent variance throughout the merged window

[Lagrange independently obtains the flat-face law and its constant](lagrange_merged_prime_total_face_and_wedge_20261211.md). In fact the curvature factor can be made explicit for every finite λ. In the interface law put score a=(2,1,0) and contrast b=(2,−1,0) on the three categories. Differentiating mean score or contrast in the interface variable s gives minus its covariance with the score. Both means fall from 2 to 0 across the front. Integrating gives aᵀCa=2 and aᵀCb=2 in the two-coordinate notation of the first section. Thus C₁₂=−2J(λ), C₂₂=−C₁₂, and η²=8J(λ), where J(λ)=∫ p_F p_R ds.

Let A=exp(λ/2) and I(A)=∫₀^∞dy/(1+Ay+y²). From x=exp(−s), y=x/A, and inversion y↦1/y within the resulting integral, 
```
 J(λ)= A ∫₀^∞ dy/(1+Ay+y²)²
     = A(2I(A)−A)/(4−A²),   A≠2,
 J(2 log 2)=2/3.
```
To see the second equality, write I as the integral of (1+Ay+y²)/(1+Ay+y²)², using equality of the constant and y² integrals by inversion and ∫ y/(1+Ay+y²)²=−I′. Completing the square gives I=2 acos(A/2)/sqrt(4−A²) below 2 and I=2 acosh(A/2)/sqrt(A²−4) above 2, and differentiation gives I′=(AI−2)/(4−A²). The A=2 value is the elementary (1+y)^−4 integral. Equivalently J=∫₀^∞du/(1+u+(u/A)²)². The latter immediately proves strict increase in λ and convergence to 1. Consequently v=2 is shape-independent along the aligned flat face, while the residual contrast variance is strictly sensitive to the front separation. The parabolic factor for every λ is 1/sqrt(1+16κJ(λ)). The closed form was checked by 18 million midpoint evaluations at nine A values, including the removable pole and both branches.

## Numerical control

The following midpoint quadrature checks the limiting Gaussian mechanism at the flat and three curved boundaries, with 4,915,200 integrand evaluations. It uses the exact bivariate normal surrogate in the cited scaling; it is **not** an enumeration of interval primes or a substitute for their arithmetic comparison.

```js
const J=4*Math.PI/(9*Math.sqrt(3))-1/3, v=2, tau2=8*J, beta=1;
const gauss=(x,s2)=>Math.exp(-x*x/(2*s2))/Math.sqrt(2*Math.PI*s2);
const rows=[];
for(const z of [100,10000,1000000])for(const k of [0,.1,1,4]){
 let m=0,q=0,x1=0;
 const L=12, B=20, n=640, dx=B/n,dt=2*L/n;
 for(let i=0;i<n;i++){
  const T=-L+(i+.5)*dt;
  for(let j=0;j<n;j++){
   const x=(j+.5)*dx,S=x+k*T*T;
   const w=Math.exp(-S)*gauss(S/Math.sqrt(z),v)*gauss(T-beta*S/Math.sqrt(z),tau2)*dx*dt;
   m+=w;q+=w*T*T;x1+=w*x;
  }
 }
 const expected=gauss(0,v)/Math.sqrt(1+2*k*tau2);
 rows.push({z,k,ratio:m/expected,varRatio:(q/m)/(tau2/(1+2*k*tau2)),meanOvershoot:x1/m});
 if(z===1000000&&[m/expected,(q/m)/(tau2/(1+2*k*tau2)),x1/m].some(r=>Math.abs(r-1)>.002))throw Error('normalization mismatch');
}
console.log({gridEvaluations:12*640*640,rows});
```
