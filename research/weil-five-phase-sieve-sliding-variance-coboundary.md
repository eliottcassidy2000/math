# The five-phase sieve oscillation does not build up in sliding windows

Let S(m) be the mean-one normalized parallel-twin singular-series correction at separation 6m, or the mean-one correction for the even-base quadratic digit test at shift m. Use the local definitions in the [parallel-twin covariance](https://github.com/eliottcassidy2000/math/blob/0ca5ff801d1b5a4eb936326db0c02ff8a30708a3/research/littlewood-parallel-twin-covariance-five-phase-and-seven-residual.md) and [quadratic covariance](https://github.com/eliottcassidy2000/math/blob/fa50b80a208a840a1c7fa1a6e96ad93bedeeef68/research/narcissistic-quadratic-normalized-series-five-phase-covariance.md). This is about those local-product forecasts, not actual prime counts.

**Theorem.** On the Haar product of the relevant prime residue groups with T the shift by 1, there is a single real mean-zero G with S−1=G∘T−G and ||G||_u ≪ u^5 for every real u≥2. Thus every window length H has centered forecast sum with L^u norm ≪ u^5 independently of H. For bounded-variation coefficients the same bound holds multiplied by their total variation after extension by zero. In particular the upper tail of the absolute window error is ≪ exp(−c y^(1/5)) on the Haar model, uniformly in H. This is not an assertion at a single adversarial starting point.

## Explicit transfer function

At each relevant prime p≥5, the single-factor correction F_p has mean one. For a nonzero local character its Fourier coefficient is
```
(2 + 2 cos(2π k d_p/p))/(p−2)^2,
```
where d_p is 3^(-1) for parallel twins and a square root of −1 for the digit model. This follows from the three overlap weights (1,2,1). The product of F_p converges in L² by independence: the local centered L² squares are O(p^(-3)), while the factors all have mean one. Its nonzero frequencies are reduced a/q for squarefree q supported on the relevant primes, with unique local factorization. Let e(x)=exp(2π i x). Define the transfer by
```
Ghat(a/q) = Shat(a/q)/(e(a/q)−1),      Ghat(0)=0.
```
The denominator is a genuine marked phase, not the size of the overlap. For r=u/(u−1) we have 1<r≤2. The bound on the numerator and |e(a/q)−1|≥4 min(a,q−a)/q give
```
Σ_(a/q≠0) |Ghat(a/q)|^r
 ≪ ζ(r) ∏_(p≥5) (1+(4p/(p−2)^2)^r)
 ≪ ζ(r)^(1+4^r).
```
For the last step, (4p/(p−2)^2)^r=4^r p^(-r)+O(p^(-r−1)) uniformly in 1<r≤2, so take logarithms and compare with the Euler product for ζ(r). As r→1, 4^r−4=O(r−1), so the right side is O((r−1)^(-5)); the bound extends over the rest of the interval by an absolute constant. The inverse [Hausdorff–Young inequality](https://link.springer.com/article/10.1007/s00208-018-01799-9) now gives the claim. In this abelian case it also follows immediately by interpolating the ℓ¹→L∞ triangle inequality and the ℓ²→L² isometry on finite Fourier sums, then taking limits. The conjugacy of the coefficients makes G real. Telescope for a window, or sum by parts for a taper. Markov's inequality with u of order y^(1/5) gives the tail statement.

## A rational lower floor, and very quiet lengths

Let V(H)=||Σ_(0≤j<H) (S∘T^j−1)||₂². Conditional expectation onto the 5-coordinate keeps just the 5-factor. Its centered values are (6,−4,1,1,−4)/9 in both models. Consequently
```
V(H) ≥ 14/81  when H ≡ ±1 (mod 5),
V(H) ≥  2/27  when H ≡ ±2 (mod 5).
```
For two adjacent positions the centered sums have numerators (2,−3,2,−3,2); four and three positions are translates of the negatives of one and two. This exact floor coexists with liminf V(H)=0: take H along growing products of the relevant primes. Translation by H then tends to the identity on L² by finite-character approximation. More precisely the Cesàro mean of V(H) over positive H tends to 2||G||₂², since every nontrivial character has zero Cesàro mean and the squared coefficients are summable. This distinguishes a persistent phase-dependent **fluctuation** from accumulated variance.

## Finite integer intervals, including moving windows

For real coefficients c_j with finite support and integer interval I, assume every m+j under consideration is in [1,X]. In the following total-variation formula, extend the coefficients by zero. For parallel twins the pinned uniform correlation estimate, expanded across pairs of shifts, gives
```
Σ_(m∈I) |Σ_j c_j (S(m+j)−1)|²
 ≪ |I| TV(c)^2 + (Σ_j |c_j|)^2 log^8(2X).
```
For the quadratic digit model the needed uniform estimate follows by the same positive residue expansion: write F_p=(p(p−4)/(p−2)^2)(1+c_p/(p−4)) with overlap multiplicities c_p supported at 0 and ±d_p. In a product at shifts m+j and m+k any selected prime divides the nonzero product of x(x²+1) for those two positive arguments x. Its size is ≤(2X³)^2, so the real CRT expansion has no larger moduli. At a prime the total positive nonconstant coefficient is ≤8/(p−4)+16/(p−4)^2. Thus the sum of coefficients of the admissible CRT classes through that support cutoff is O(log^8(2X)), each with counting error at most one. Restoring density terms beyond the cutoff is negligible by the convergent product of 1 plus the local coefficient divided by sqrt(p). The one-factor version has log^4(2X) error. This proves the same centered estimate for sliding digit windows.

In particular for an H-point box the mean square over the interval of starts is O(1) as soon as |I| ≳ H² log^8(2X). No corresponding replacement by the observed four-prime count was made. This supplements the [first unsigned height and synchronization work](https://github.com/eliottcassidy2000/math/blob/6122a6410e9be6044752aaaab741512ac00faac5/research/weil-gilbreath-first-touching-join-twenty-append-synchronization.md) only as a structural contrast: a scalar forecast can telescope while the actual absolute-difference state still needs its marks. Other archive comparisons are [isolated phase at one dyadic precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-isolated-dyadic-depth-binary-quotas.md) (small phase survives all coarser reports) and [factorial moment lifting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/factorial-moment-lift-with-descending-seed-precision.md) (keep the basis addressing a loss). Neither supplies the missing arithmetic estimate.

## Exact check of the five-wheel floor

```js
const w=[6,-4,1,1,-4];
const energy=h=>w.reduce((sum,_,i)=>{
 let v=0;for(let j=0;j<h;j++)v+=w[(i+j)%5];return sum+v*v;
},0);
if([0,1,2,3,4,5].map(energy).join()!=="0,70,30,30,70,0")
 throw Error("five-phase variance");
```
