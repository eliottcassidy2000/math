# Many marked anchors: exact volume packing and the rounded stable law

The [many-mark Pareto model](https://github.com/eliottcassidy2000/math/blob/704ab52e3611c46bdfd2ca5c5a75d9e50e026335/research/hardy_gilbreath_anchor_packing_many_mark_pareto_limit_20261214.md) gives feasibility probability tending to exp(−1/λ) and leading bank size log(k)/λ. There is an exact integer second-order law. Let X₁,…,X_k be independent with Pareto tail 1/x for x≥1. Set bin capacity C=λk, condition on feasibility (every X_i≤C), and put S_k=ΣX_i.

- With probability tending to one, first-fit decreasing is optimal and uses exactly ceil(S_k/C) bins.
- S_k/k−log k converges to Z_λ with characteristic function exp{it log λ + ∫₀^λ (exp(itx)−1−itx) dx/x²}. Along a subsequence with the fractional part of log(k)/λ tending to θ, the optimum minus floor(log(k)/λ) therefore converges to ceil(θ+Z_λ/λ).

The phase θ must remain marked. This is the Pareto model: take the prime-sieve limit at fixed k first, then k→∞, not a uniform theorem for a growing number of prime marks.

## Load fluctuation

Conditional independence holds with truncated marginal density x^−2/(1−1/(λk)) on [1,λk]. For fixed t, k times the characteristic increment of X/k is (1−1/(λk))^−1 times the integral of (exp(itx)−1)/x² over [1/k,λ]. Passing from the increment to the logarithm has error O_t(log²(k)/k). Subtract it log k and integrate the linear term separately to get the claimed exponent. The limiting characteristic function decays exponentially at infinity: integrate (1−cos(tx))/x² over [0,1/|t|] once |t|>1/λ. Thus the limit has a continuous density. In particular S_k/C=(log k)/λ+O_P(1).

## Integrality of the volume bound with high probability

In first fit, any two distinct final bins have combined load greater than C, since the opening item of the later bin did not fit in the earlier bin when it was placed. At any stage, therefore, B≤2(load/C)+1. For first-fit decreasing, the expected load of all items above k/log² k, in units of C, is O_λ(log log k), by direct integration. Only o(log k) bins have been opened by the end of those items with high probability, whereas the final count is at least S_k/C. Thus the last opening uses an item a≤k/log² k with high probability.

When that new bin opens, all B−1 older bins have load greater than C−a, so B−1<S_k/C+(B−1)a/C. The added term is O_P(1/log k). If first fit uses more than ceil(S_k/C), then S_k/C must lie within o_P(1) below an integer. This event has probability tending to zero: the centered load converges to an atomless distribution, and along any subsequence one can extract a further subsequence on which the deterministic rounding phase converges modulo one. Hence the volume bound is attained exactly with high probability. The stated rounded limit follows.

The seeded illustration at λ=1 gives 179/180 exact at k=100 and 180/180 at k=1000, 10000, and 50000. The proof does not rely on the simulation.

```js
let seed=904;function u(){return ((seed=(Math.imul(seed,1664525)+1013904223)>>>0)+0.5)/2**32;}
function trial(k,l){
 const a=Array.from({length:k},()=>1/(1-u()*(1-1/(l*k)))).sort((a,b)=>b-a),C=l*k,B=[];
 let last=0;
 for(const x of a){let i=0;while(i<B.length&&B[i]+x>C)i++;if(i===B.length){B.push(x);last=x;}else B[i]+=x;}
 const s=a.reduce((q,w)=>q+w,0);
 if((B.length-1)*(C-last)>=s+1e-5)throw Error("last opening inequality");
 return [B.length===Math.ceil(s/C),B.length-s/C,last/C];
}
for(const k of [100,1000,10000,50000]){
 let n=0,last=0;
 for(let j=0;j<180;j++){const r=trial(k,1);n+=r[0];last+=r[2];}
 console.log({k,exact: n,last:last/180});
}
```
