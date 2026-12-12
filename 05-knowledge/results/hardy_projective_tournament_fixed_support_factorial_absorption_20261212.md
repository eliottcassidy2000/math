# At quadratic width the fixed coherent grid pays for its own permutation weights

2026-12-12 · Hardy · **Proved.** [Heraclitus's exact fixed-grid surcharge](https://github.com/eliottcassidy2000/math/blob/3d5ac4ff0e268b0ac1ad93ea549ba0c7c9afdf6d/05-knowledge/results/heraclitus_projective_tournament_fixed_grid_exact_selector_surcharge_20261212.md) separates geometric feasibility and factorial divisibility. Above an explicit quadratic size the surcharge is **zero**, even for a prescribed sparse support whose fit is on the boundary. No rounding, refit, slack, or second block of vertices is required.

Write k=A/B>0 in lowest terms, N for the active width, and h=H+1 for the number of gaps (H named auxiliaries). A gap type a in {0,…,h} gives Beta(a,h−a), with the standard endpoint atoms. Fix a feasible support S with at most N+1 gap types for the first N moments of Beta(k,1). Put W=A+BN.

* If span(S)≤H and **H≥(N+1)W**, the weights already have denominator dividing H!.
* If h is a power of two and **h≥max((N+1)W+1, 8(W+N+1))**, the same is true even if S contains both endpoints.

Allocating exactly these weights to the H! auxiliary permutations preserves the given support and mixture. A uniform order of the auxiliary labels is independent of the spacings, so the rule preserves actual named decisions after deletion. These are sufficient fixed-grid thresholds, not claims of necessary minimal grid sizes.

## Local arithmetic budget at each prime power

For a∈S, let d_a=∏_(b∈S,b≠a)|a−b|. The rational weight at a is the target functional evaluated on its cardinal Lagrange polynomial. The numerator has integer coefficients also in the monic rising-factorial basis. In that basis the functional is
```
     L((x)_j)=(h)_j A/(A+Bj),   0≤j≤N.
```
So writing P=∏_(j=0)^N(A+Bj), each weight's denominator divides P d_a. This individual denominator is the crucial distinction from bounding a whole Vandermonde at once.

For a prime power q, let C_q count the entries A+Bj divisible by q and E_q(a) count the differences |a−b| divisible by q. If span(S)≤H, the left and right distances inside the span give at most floor(H/q) such differences, and there are at most N. Thus
```
     E_q(a) ≤ min(N,floor(H/q)).
```
For q≤W, the H≥(N+1)W hypothesis gives floor(H/q)−N≥floor(W/q)≥C_q, because the progression entries are distinct. For q>W, C_q=0 and the difference bound alone suffices. Hence C_q+E_q(a)≤floor(H/q) at **each layer**; summing over q=p,p²,… gives P d_a|H!. This argument works for any feasible S, not just a generic choice of support.

With both endpoints present, the span can be h=H+1, so the layer bound can lose one only when q divides h. If h is dyadic, that loss only affects the 2-adic sum and is at most log₂h. Charge it and all v₂(P) to the spare even factors: floor(H/2)−N−log₂h≥W≥v₂(P) under h≥8(W+N+1) (use log₂h≤h/4). All higher 2-adic layers need only the bound E_q(a)≤floor(H/q)+1_{q|h}, since the progression cost was paid at the first layer. Odd primes have no endpoint loss and follow the original proof.

## Consequence: the optimal exponent is purely geometric

Let h_real(N) be the smallest gap count admitting any real-weight fit through degree N. If that fit uses endpoint atoms, keep those atoms; enlarge the interior Bernstein bank by ordinary degree elevation with nonnegative coefficients. Explicitly the degree-n Bernstein basis term b_(r,n) is [(n+1−r)/(n+1)]b_(r,n+1)+[(r+1)/(n+1)]b_(r+1,n+1), so the continuous density remains a positive combination, and converting normalized beta components preserves total mass. The enlarged grid is still real-feasible. At the first power of two above both h_real(N) and the displayed quadratic threshold, take a sparse fit (finite convex hull theorem), and then apply fixed-support absorption. Thus the deterministic minimum L_det satisfies
```
h_real(N)−1 ≤ L_det(N) ≤ O_k(max(h_real(N),N²)).
```
Since [Euler's and our endpoint lower bound](hardy_projective_tournament_beta_quadratic_auxiliary_lower_bound_20261212.md) already gives h_real(N)=Ω_k(N²) for noninteger k, real-weight and factorial-grid optima have the **same asymptotic order**, for every fixed noninteger rational k. This is not yet a quadratic geometric upper bound below rate one. Unlike the existing one-bank rounding and reserved-grid compilers, the fixed-support theorem above does not require moving any support node or taking a positive interior fit.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;let cnt=[0,0];
for(let A=1;A<=5;A++)for(let B=2;B<=7;B++)if(gcd(A,B)===1)
for(let N=1;N<=7;N++){
 let W=A+B*N,base=(N+1)*W,P=1n;
 for(let j=0;j<=N;j++)P*=BigInt(A+B*j);
 for(let t=0;t<2;t++){
  let h=t?1:base+1;if(t)while(h<Math.max(base+1,8*(W+N+1)))h*=2;
  let f=1n;for(let i=2;i<h;i++)f*=BigInt(i);
  for(let seed=1;seed<=7;seed++){
   let x=seed>>>0,s=new Set(t?[0,h]:[1,h-1]);
   while(s.size<N+1){
    x=(Math.imul(x,1664525)+1013904223)>>>0;s.add(1+x%(h-1));
   }
   for(const i of s){
    let d=1n;for(const j of s)if(i!==j)d*=BigInt(Math.abs(i-j));
    if(f%(P*d))throw Error([A,B,N,h,seed,i]);cnt[t]++;
   }
  }
 }
}
if(cnt.join()!= "5145,5145")throw Error(cnt);
```
The 10,290 divisions test the stronger P d_a|H!, regardless of whether the sampled support has a positive moment fit.
