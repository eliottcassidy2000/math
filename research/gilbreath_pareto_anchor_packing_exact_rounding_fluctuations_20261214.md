# Pareto anchor banks hit the volume bound exactly with high probability

[Hardy’s leading law](https://github.com/eliottcassidy2000/math/blob/704ab52e3611c46bdfd2ca5c5a75d9e50e026335/research/hardy_gilbreath_anchor_packing_many_mark_pareto_limit_20261214.md) gives about (log k)/λ anchors for k furnished marks at cap H^(λk). In the same strictly iterated limit, **the minimum is exactly the ceiling of the total normalized least-factor weight with probability tending to one, conditional on feasibility.** It also has explicit order-one fluctuations, with integer rounding phase retained.

First take the prime-sieve limit at each fixed admissible menu size k as in Hardy and [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/ded2fcaad761e60de94119ad0a034341b1cbd28c/abstract-concepts/gilbreath-prime-launch-least-factor-pareto-marks.md). Then take k→∞. Write Yᵢ for the independent Pareto marks with tail 1/y on y≥1. Conditional on feasibility, Yᵢ are independent with density y⁻²/(1−1/(λk)) on [1,λk]. The normalized bin weights are Xᵢ=Yᵢ/(λk) and T=ΣXᵢ. Bins have strict capacity one. All deterministic boundary equalities have probability zero in this model. Joint convergence for fixed k transfers all finite subset-sum comparisons from the prime model.

## A deterministic packing criterion

Fix ε>0 and let m=ceil(T). If the items larger than ε fit in at most m legal bins and T≤m(1−ε), all items fit in m bins. Pad the large-item packing to m bins, then add the small items greedily wherever they fit, using any order. If an item x≤ε cannot fit strictly, every bin already has load ≥1−x≥1−ε. In that case, adding the unplaced positive item would make the full total strictly greater than m(1−ε), a contradiction. The volume bound gives optimality. The point is to **fill slack in the existing large bins**, not to charge an additional bin for each large item.

Set ε=(log k)⁻². In the conditional model the expected *total weight* in items >ε is log(1/ε)/(λ(1−1/(λk))) for sufficiently large k. Next-fit packs any collection of strict unit items of total V in fewer than 2V+1 bins: pair consecutive disjoint bins, since the first item of the latter did not fit in the former. Thus the large items use o(log k) bins in probability by Markov (whereas their number can exceed log k). The total T=(log k)/λ+Oₚ(1), by the mean and variance bounds or the limit below. The first criterion holds with probability 1−o(1).

## The fluctuation law removes the thin terminal reserve

Let Zₖ=ΣYᵢ/k−log k. Under the same conditioning Zₖ converges in distribution to Zλ with characteristic function
```
E exp(it Zλ) = exp{ it log λ + ∫₀^λ (exp(itx)−1−itx) dx/x² }.
```
Indeed, the density of Yᵢ/k on [1/k,λ] is x⁻²/[k(1−1/(λk))]. For fixed real t, let Iₖ=∫_(1/k)^λ (exp(itx)−1) dx/x². The log characteristic function of the sum is Iₖ+o(1): the one-item increment is Iₖ/[k(1−1/(λk))]=Oₜ(log k/k), so both the quadratic log remainder and the normalization error vanish after multiplying by k. Subtract it log k and integrate the linear part to obtain the displayed expression, continuous at t=0. The usual characteristic-function continuity theorem gives convergence.

The limit has a continuous bounded density: the modulus of its characteristic function is the exponential of −∫₀^λ(1−cos(tx)) dx/x², which is ≤exp(−c|t|) for |t|≥2/λ by restricting |t|x to [1,2]. Fourier inversion applies. Consequently, even if the lattice translates with k, the probability that T lies within any o(1) of an integer tends to zero. To see this, restrict Zₖ/λ to a compact interval by tightness. Any subsequence of the lattice translations has a further convergent subsequence mod 1. On that compact interval, shrinking neighborhoods can only accumulate on a finite translated set, which has limit probability zero since the law has a density.

Now mε=Oₚ(1/log k), so the probability that ceil(T)−T<mε tends to zero. Both deterministic criteria therefore hold simultaneously with probability tending to one. In particular, along subsequences with frac((log k)/λ)→θ, the optimal count minus floor((log k)/λ) converges in law to ceil(θ+Zλ/λ). This uses the fixed-menu sieve limits first; it is not a uniform theorem in k for actual primes and says nothing about addresses supplied by the long fold. The feasibility probability remains exp(−1/λ) before conditioning.

## Cross-archive reads

- [Height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md): treat ceil(total) as a lower certificate, not a packing theorem. The greedy criterion separately certifies equality.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): keep the residual capacity of the already-built bins; independently paying for large and small parts discards the needed compatibility.
- [Profinite collision moment ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-collision-holder-ladder.md): make the conditioning and order of exhaustion explicit before passing from arithmetic factors to the independent heavy-tail law.

## Reproducible conditional stress test

This tests the deterministic sufficient conditions, not the exact frequency of optimality when they fail. Across the fixed-seed 1,800 simulated packs below, the large-item condition never failed; the 1,540 samples also meeting the reserve condition all packed exactly at ceil(total).
```js
let seed=777;const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)+0.5)/2**32;
function check(k,lam,reps){
 let volume=0,large=0,proved=0,packed=0;
 const eps=1/(Math.log(k)**2);
 for(let r=0;r<reps;r++){
  let S=0;const big=[],small=[];
  for(let j=0;j<k;j++){const x=1/(lam*k*(1-rand()*(1-1/(lam*k))));S+=x;(x>eps?big:small).push(x);}
  const m=Math.ceil(S),bins=[];let curr=0;for(const x of big){if(curr+x>=1){bins.push(curr);curr=0;}curr+=x;}if(curr)bins.push(curr);
  if(S<=m*(1-eps))volume++;
  if(bins.length<=m)large++;
  if(!(S<=m*(1-eps)&&bins.length<=m))continue;
  proved++;while(bins.length<m)bins.push(0);
  for(const x of small){const j=bins.findIndex(y=>x+y<1);if(j<0)throw Error("greedy failed");bins[j]+=x;}
  if(bins.length!==m||!bins.every(x=>x<1))throw Error("bin limit");
  packed++;
 }
 return {k,lam,reps,volume,large,proved,packed};
}
console.log([check(1024,1,600),check(16384,1,400),check(65536,1,200),check(16384,.5,300),check(16384,2,300)]);
```
