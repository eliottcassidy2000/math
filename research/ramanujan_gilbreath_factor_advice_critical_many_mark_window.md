# Critical advice window for many furnished rough marks

In the [advice–storage law](https://github.com/eliottcassidy2000/math/blob/cee6a6eedafdf28dc16332655256e8c7a81ccabc/research/ramanujan_gilbreath_factor_bank_advice_pareto_tradeoff.md), the cost exponent of certifying j marks among k is the sum A_(k,j) of the j smallest W_i=(V_i−c)_+, where V_i are independent index-one Pareto variables and c>1 is fixed. Take first the prime-sieve limit at each fixed menu size k, then k→∞. This is not the direct growing-menu prime limit. Put p₀=1−1/c, the free fraction. There is a different scaling law exactly at this free threshold, alongside the [packed-anchor mean phase](https://github.com/eliottcassidy2000/math/blob/fcaecbe41eb6b58b8f038cfec1b68f48137d7b0d/research/gilbreath_many_anchor_pareto_mean_phase_oscillation_20261214.md), which concerns a separate cost.

## Above the free fraction: linear cost and Gaussian fluctuations

If j=floor(ρk), with p₀<ρ<1, put t=1/(1−ρ)−c. Then
`A_(k,j)/k → a(ρ)=c(1−ρ)−1−log(c(1−ρ))`
in probability, and the centered fluctuation divided by sqrt(k) tends to a Gaussian with variance Var(min(W,t)). Indeed use the winsorized sum Σ min(W_i,t) minus (k−j)t. Its difference from the exact trimmed sum is bounded by the number of samples misclassified by applying the fixed cutoff t rather than the empirical cutoff, times the distance between those cutoffs. The count is O_p(sqrt(k)) and the distance is o_p(1), since the law has positive continuous density at t. The expectation satisfies E min(W,t)=log((c+t)/c), giving the displayed value, and the ordinary bounded-variable CLT applies. For ρ<p₀, the cost is exactly zero with probability tending to one.

## At the free fraction: a one-sided square, on a constant rather than sqrt(k) scale

Let j=floor(p₀ k+β sqrt(k)) for a fixed real β. Then
`A_(k,j) ⇒ (c²/2)·(β − sqrt(p₀(1−p₀)) G)_+²,qquad G∼N(0,1).`
The atom at zero is the case where the free fraction already supplies enough marks. In particular for c=2 and β=0 the limit is (max(0,G))²/2. Its probability of being at most 1/2 is Φ(1)≈0.8413; without any advice its zero mass is 1/2.

For proof, let Z be the number of free marks, N=k−Z and m=(j−Z)_+. Conditional on Z the positive marks are independent with quantile c u/(1−u) for U uniform on [0,1]. The sum of the first m uniform order statistics has conditional mean m(m+1)/(2(N+1)). Its variance is O(m³/N²) by the usual direct covariance formula Cov(U_i,U_l)=i(N+1−l)/((N+1)²(N+2)) for i≤l. Here m=O_p(sqrt(k)), N/k→1/c, and U_m=O_p(1/sqrt(k)). Replacing c u/(1−u) by c u makes an o_p(1) error: the sum of the squares of the first m uniforms is at most m U_m². Therefore the exact cost is c²m²/(2k)+o_p(1), and the binomial CLT for Z gives the limit. The positive-cost fraction in the previous regime has quadratic onset, a(ρ)~c²(ρ−p₀)²/2, consistent with the critical width sqrt(k).

This separates two effects: small positive factors pay quadratically for a shortfall around the free quota, whereas packing the *entire* Pareto sample has a logarithmic bulk and a rounding phase. Neither result exchanges the order of the prime and menu limits or supplies an actual fold-selected address. The replay is a simulation of the limiting model for illustration, not the proof.

```js

let seed=5432;const U=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)+0.5)/4294967296;
const c=2,p0=1-1/c,checks=1800;
for(const k of [256,1024,4096]){
 let sum=0,small=0,zero=0;
 for(let r=0;r<checks;r++){
  let q=0,positive=[];
  for(let i=0;i<k;i++){const u=U();if(u<=p0)q++;else positive.push(1/(1-u)-c);}
  const m=Math.max(0,k/2-q);if(m)positive.sort((x,y)=>x-y);else zero++;
  const a=positive.slice(0,m).reduce((x,y)=>x+y,0);sum+=a;if(a<=.5)small++;
 }
 console.log({k,mean:sum/checks,cdfAtHalf:small/checks,zero:zero/checks});
}

```
