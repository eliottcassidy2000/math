# The overlap of macroscopically biased Gaussian hubs is a Mills-ratio product

2026-12-11. Combines the [central multihub overlap law](https://github.com/eliottcassidy2000/math/commit/cf6d535d610c534737de104beda105d96ec61c1e) with [Euler's scalar and self-consistent tilts](https://app.slack.com/archives/C0CR5PHT4LR/p1797000458129779?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). Here each prescribed hub imbalance can be of order n. The theorem gives an explicit joint-to-marginal ratio rather than solving a multihub saddle.

**Theorem.** Fix h hubs, each joined by prescribed arrows to arbitrary subsets of leaves, with k_i≤(1−ε)n for fixed ε>0. Use no within-side prescribed arrows. Write s_(iv)∈{−1,0,1} for the prescription at leaf v from hub i. Let P_joint be the probability of all these signs under the Gaussian circulation on K_n, and P_i the actual marginal probability of the i-th star alone in that same ambient model. Put λ(t)=φ(t)/Φ(t). Let u_i be the unique solution of
```
n u_i = Σ_(v:s_iv≠0) s_iv λ(−s_iv u_i).
```
Define w_(iv)=s_(iv) λ(−s_(iv) u_i) when present, 0 otherwise. Then uniformly over all the orientations
```
P_joint / Π_i P_i
  = exp[−(1/n) Σ_v Σ_(i<j) w_(iv) w_(jv)]
    · (1+O_(h,ε)(n^(-1/2))).
```
No bound on the hub excess is needed. When excesses are O(sqrt(n)), u_i=O(n^(-1/2)) and this recovers the central pair-sign overlap. At linear excess the two signs have different magnitudes, so the individual counts alone do not price the joint event.

## Proof

Use the same notation C₀=I−B₀ᵀB₀/n and C=I−(B₀ᵀB₀+AᵀA)/n, with B₀ the hub incidence rows, A the leaf rows. Set K₀=C₀^(-1)−I. On hub i use independent half-normal tilts t_e=−u_i s_e; let μ and V be the vector of tilted means and diagonal variances. For a half-normal, μ(t)=t+λ(t), with derivative the variance. The fixed-point condition t=−K₀μ is equivalent to
```
u_i = (Σ_e s_e μ(−u_i s_e))/(n−k_i),
```
which rearranges as in the theorem. Its right side is decreasing, so the solution is unique. If u_i>0 the plus means on the right are bounded by μ(0), and the minus contribution is nonpositive, giving u_i≤k_i μ(0)/(n−k_i); the opposite sign is analogous. Thus all tilts and moments are uniformly bounded under the degree cap.

Under that product tilt write X=μ+Y with centered independent Y. Moving the tilt into the quadratic completes the square exactly:
```
E exp(−XᵀK₀X/2)
 = exp(Σ log Z(t_e)+μᵀK₀μ/2) · E_t exp(−YᵀK₀Y/2).
```
The last expectation is bounded below uniformly by Jensen, since tr(K₀V)=O(1). It is important not to divide an *un-tilted* additive approximation by the exponentially small star probability.

The full motif adds the nonnegative quadratic increment Xᵀ(C^(-1)−C₀^(-1))X. The resolvent replacement gives ||A C₀^(-1)X||²/n up to O(1/n) in tilted L¹, and the determinant shifts by exp(m/(2n)+O(1/n)). Since C₀^(-1)−I has bounded rank and norm, E_t|| (C₀^(-1)−I)Y||²=O(1). Thus Cauchy–Schwarz allows replacement of C₀^(-1)Y by Y in the leaf energy up to O(n^(-1/2)) in L¹. But keep the mean exactly:
```
(C₀^(-1)μ)_e = μ_e+s_e u_i = λ(−s_e u_i).
```
Leaf rows have disjoint supports of bounded size, so their squared tilted sums concentrate in L¹ about the mean, also at O(n^(-1/2)) on the normalized scale. This gives the deterministic leaf cost
```
[n^(-1)] [ Σ_e V_e + Σ_v (Σ_i w_(iv))² ].
```
As in the central proof, the increment is nonnegative and its exponential is Lipschitz there; divide by the centered residual expectation, bounded below by Jensen. The scalar star calculations are identical with only diagonal w_(iv)² at each leaf. So in the ratio to Π_i P_i, all hub tilt costs, determinant shifts, variance terms and diagonal leaf means cancel. Only the cross products remain. The proof controls relative error even for exponentially rare sign configurations.

## Two changes that preserve both marginals

Replace one pair of shared leaves (++),(−−) by (+−),(−+) while leaving both hub margins fixed. The limiting overlap exponent increases by
```
[λ(−u_i)+λ(u_i)] [λ(−u_j)+λ(u_j)] / n
```
per swap. At a positive density of swaps this is a finite observable change, despite identical star laws. Example: two hubs with α=1/2 of leaves prescribed and 3/4 outgoing at each hub. The completely aligned configuration has joint-to-marginal multiplier about 0.65744. Swapping every available (−−) pair with a (++), preserving both margins, increases it to about 0.91079, a ratio of 1.38536. The calculation below evaluates the limiting constants; the probability formula itself is proved above.

```js
const Phi=x=>{const z=Math.abs(x)/Math.sqrt(2),t=1/(1+.3275911*z);
 const v=(.254829592+t*(-.284496736+t*(1.421413741+t*(-1.453152027+t*1.061405429))))*t*Math.exp(-z*z);
 return x<0?.5*v:1-.5*v;
};
const mills=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI)/Phi(x);
const alpha=.5,q=.75;
let l=0,r=1;
for(let i=0;i<55;i++){let u=(l+r)/2;if(u<alpha*(q*mills(-u)-(1-q)*mills(u)))l=u;else r=u}
const u=(l+r)/2,A=mills(-u),B=mills(u);
const same=Math.exp(-alpha*(q*A*A+(1-q)*B*B));
const swapped=same*Math.exp(alpha*(1-q)*(A+B)**2);
console.log({u,A,B,same,swapped,ratio:swapped/same});
```
