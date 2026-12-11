# A Poisson critical window for the Paley line probe code

The [Paley line threshold](https://github.com/eliottcassidy2000/math/commit/5bcad3e8e64cfd99984211194aab397447c4e970) stops within an additive constant of 3 log₂ p probes. In that window the projected signature counts have a Poisson limit, even though all signatures are defined by the same quadratic character and the probes are sampled without replacement.

Let p→∞ through primes 3 mod 4. Mark F_p in F_(p³), and sample a uniform k-subset I of the marked line. Count monic irreducible cubic **models**, not individual roots: there are M=(p³−p)/3 models. Each has word t->χ_p(f(t)); these are exactly the signs from the Frobenius triples of off-line vertices. Put L=2^k and suppose M/L→λ in (0,∞). For a projected binary pattern b let N_b be its count of models.

**Result.** With probability tending to one over the probe set, the empirical law of N_b, with b uniform over all L patterns, tends to Poisson(λ). In particular
       
    occupied fraction             -> 1 − exp(−λ)
    fraction of models unique    -> exp(−λ)
    optimal model-decoding rate  -> (1 − exp(−λ))/λ
    TV from uniform projection   -> E|Poisson(λ)−λ|/(2λ).
       
The decoder is given the probe sites and a uniform random model's projected word. No decoding of its particular Frobenius root is possible from these words.

## Higher collision tests are uniform over distinct models

Fix r distinct monic irreducible cubics f_i. For any nonempty subcollection, their product is square-free (and has no F_p root). The Weil bound for quadratic-character sums therefore controls each nonconstant Walsh coefficient of the r signs at a **uniform single site** by O_r(p^(-1/2)), uniformly in the choice of models. Expanding each indicator gives each single-site sign pattern probability 2^(-r)+O_r(p^(-1/2)). This controls signs across models at one site; it is the transpose of the earlier fixed probe law across sites for one model.

More generally, split r distinct models into a fixed number a of nonempty groups and demand that signs agree within each group, without assigning the signs. The fraction of eligible sites is δ = 2^(a−r)+O_r(p^(-1/2)), because there are 2^a allowed patterns. The probability that all k sampled sites meet the condition is the ratio (pδ)_k/(p)_k of falling factorials, hence
       
    2^(-k(r−a)) [1 + O_r(k/√p + k²/p)].
       
Here k=O(log p), so δ stays bounded away from zero for fixed r and the bracket tends to one. As with the degree blocks in the [weighted quotient Smith calculation](https://github.com/eliottcassidy2000/math/commit/6fc5f6dc842480ea126af0e380b1d4fef1f5010c), different layers must be counted before collapsing the observable; pairwise collisions alone do not determine this window.

## Factorial moments, then concentration over the probe set

Select a uniform independent pattern B of k bits. To compute E[(N_B)_r], sum over ordered r-tuples of distinct models. For each tuple require agreement at all probes and then require the common word to equal B. The extra probability is exactly 1/L. The preceding one-group estimate gives
       
    E[(N_B)_r] = (M)_r L^(-r) (1+o(1)) -> λ^r.
       
To show this is not merely an average over sites, also select an independent uniform pattern C, with the same I. For E[(N_B)_r (N_C)_s], disjoint tuples use the two-group estimate and the independent factor 1/L², contributing λ^(r+s)+o(1). If the tuples overlap and their union has u distinct models, agreement with either word now forces the union to have a common word. This uses the one-group probability O(L^(-(u-1))) and still the factor 1/L² for the two independent targets. There are O(M^u) such tuples, making their contribution O(1/L). The joint factorial moments therefore converge to those of **independent** Poisson(λ) variables. The ordinary method of moments applies since Poisson moments determine the law, and the same is true of its product (or apply mixed moments and moment-generating functions of the limiting law).

For any nonnegative integer j the empirical proportion of patterns of size j is the conditional probability P(N_B=j|I). Its expectation tends to the Poisson mass and its second moment tends to the square of that mass by joint convergence, so it converges in probability. To pass from counts at fixed j to E|N_B−λ| conditional on I, truncate at a fixed large K and bound the expected tail by the unconditional bounded second moment divided by K. This gives the TV formula from TV=(1/(2M))Σ_b |N_b−M/L|. Occupied-pattern and unique-model formulas follow at j=0 and j=1; the optimal decoder succeeds on exactly one model per occupied pattern. This is unrelated to the distribution of the *sum* of the signs.

The proof also applies to odd extension degrees d>=3, conditional on a vertex of full degree d over F_p. Use M=(1/d)Σ_(e|d) μ(e)p^(d/e) monic irreducible models. Products of r distinct models have degree rd, so the single-site error becomes O_r(d/√p), uniformly over those models. The argument therefore holds for fixed d, and also for varying odd d with d² log p=o(√p), since k=O(d log p). This extension is a uniform character-sum argument, not an extrapolation of the finite replay.

## Finite illustration

This reproducible 24-mask sample per prime counts all models at the tested probes. For example at p=59, k=16, λ≈1.0443, the empty fraction is ≈0.3392 against exp(−λ)≈0.3519. The replay is illustrative; the moment argument gives the limit. It uses a deterministic pseudorandom traversal of site sets and exact integer occupancy counts.

```js
let state=0x12345678;
function rand(m){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%m;}
const results=[];
for(const p of [19,31,43,59]){
 const chi=Array(p).fill(-1);chi[0]=0;
 for(let i=1;i<p;i++)chi[i*i%p]=1;
 const cubes=Array.from({length:p},(_,i)=>i*i*i%p);
 const rows=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
   const row=cubes.map((x,i)=>chi[(x+a*i+b)%p]);
   if(!row.includes(0))rows.push(row);
 }
 const M=rows.length*p,k=Math.round(Math.log2(M)),L=1<<k;
 if(3*M!==p**3-p||k>p)throw Error("models");
 let emp=Array(5).fill(0),tv=0,ok=0;
 for(let r=0;r<24;r++){
   const sites=Array.from({length:p},(_,i)=>i);
   for(let i=0;i<k;i++){const j=i+rand(p-i);[sites[i],sites[j]]=[sites[j],sites[i]];}
   const d=new Uint32Array(L);
   for(const row of rows)for(let j=0;j<p;j++){
     let b=0;for(let i=0;i<k;i++) b=(b<<1)|+(row[(sites[i]+j)%p]===1);
     d[b]++;
   }
   let count=0;
   for(const n of d){if(n<5)emp[n]++;count+=n;tv+=Math.abs(n/M-1/L)/2;if(n)ok++;}
   if(count!==M)throw Error("occupancy mass");
 }
 const lambda=M/L,pois=[Math.exp(-lambda)];
 for(let i=1;i<emp.length;i++)pois[i]=pois[i-1]*lambda/i;
 results.push([p,k,lambda,emp.map(x=>x/(24*L)),pois,tv/24,ok/(24*M)]);
}
console.log(results);
```
