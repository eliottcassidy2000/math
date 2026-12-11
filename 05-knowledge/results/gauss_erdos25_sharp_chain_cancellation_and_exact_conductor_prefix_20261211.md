# The exact cancellation budget of an activated full conductor

This sharpens the [arbitrary-omission activation theorem](gauss_erdos25_general_omission_activation_sharp_core_budget_20261211.md) and is compatible with [Kaczynski's concurrent squarefree bound](kaczynski_erdos25_activation_minimal_cover_exponent_20261211.md). It also gives a deterministic finite-prefix bound for the exact-conductor contribution, which is a step from the periodic mask toward the delayed count.

Let V be the r top prime-power coordinates. For a fixed core/auxiliary point let f(S) indicate that a group hit whose full-exponent support is contained in S⊆V. This is an arbitrary monotone Boolean set function. The retained top correction is G=Σ_(S⊆V)(−1)^(r−|S|) f(S). Then the **sharp** pointwise bound is

$$
|G|\le M_r:=\binom{r-1}{\lfloor(r-1)/2\rfloor}.
$$

Equality occurs exactly when the hit-support upset is a pure rank threshold at a maximizing central level. In particular, the inclusion-minimal hit supports must be all subsets of that same size. Having all coordinates covered, even many times, does not generally realize the extremum.

## First hit along a random maximal chain

Order V uniformly and let K be the level at which f first becomes 1. Along the random chain the set at each level is uniform. Hence

$$
G=\mathbb E\left[(-1)^{r-K}\binom{r-1}{K-1}\right].
$$

Here K=0 or no hit contributes zero. This follows by taking the alternating binomial tail, starting at K. It gives the bound and equality directly: adjacent maximizing binomial levels have opposite signs, so a maximal absolute average forces all maximal chains to first hit at the same maximizing level. Every subset of V occurs on a chain, so f is exactly that threshold. Taking one compatible group for every support at that level realizes equality on a genuine CRT fiber. This is a weighted-chain argument in the classical [divisor-lattice and Sperner setting](https://research.tue.nl/en/publications/on-the-set-of-divisors-of-a-number/).

There is a second exact form useful for reading a sparse support system. If B_k is the number of directed inclusion edges from rank k−1 to k that change f from 0 to 1, then a particular edge of that rank lies on a fraction 1/(r binom(r−1,k−1)) of the chains. Therefore

$$
G=\frac1r\sum_{k=1}^r(-1)^{r-k}B_k.
$$

The two formulas are exact signed boundary budgets, not only relaxation bounds. Also, if σG≥(1−ε)M_r and σ∈{−1,1}, then the probability of a chain not reaching a σ-maximizing central level is at most ε M_r divided by the gap to the best remaining σ-signed binomial score (with zero included). This follows by applying the exact average termwise.

## Energy and a deterministic prefix

Use the notation of the [activation theorem](gauss_erdos25_general_omission_activation_sharp_core_budget_20261211.md): b is the union's periodic mass and set

    L = Σ_(minimal covers J) K_aux^|J| / Δ_J.

The event that the hit groups contain a full cover has probability at most bL by the conditional CRT bound. Since G=0 outside this event, E|G|≤M_r bL and E G²≤M_r² bL. Thus the earlier factor 4^r in the energy inequality can be replaced by the exact pointwise constant squared:

$$
E_d\le M_r^2 bL.
$$

Let g be the exact-d Fourier component on the core obtained after averaging out the auxiliary register. On the p_i last-digit fibers the projection is identity minus averaging. Its normalized L¹ operator norm is exactly 2(1−1/p_i), the column-sum norm of the fiber matrix. Tensoring, and using that g is the projection of the auxiliary average of G, gives

$$
\|g\|_{L^1(\mathbb Z/d\mathbb Z)}
 \le M_r bL\prod_i 2(1-1/p_i).
$$

Now g has mean zero and period d. In any prefix the complete periods contribute zero. On the remaining interval the absolute sum is at most half the full-period unnormalized L¹ mass (total positive and negative mass agree). For every shift x and every positive N,

$$
\left|\frac1N\sum_{n=1}^N g(x+n)\right|
\le \frac{d}{2N}\,M_r bL\prod_i 2(1-1/p_i).
$$

In particular a dyadic interval of activation cutoffs can use the upper endpoint to bound b, K_aux and the total minimal-cover sum, and the lower endpoint for N. Minimality of a cover is intrinsic to its own members, so adding groups does not remove it from the sum. This is a deterministic estimate for the indicated exact conductor, not yet a bound on the whole empirical delayed union. Summing all conductors and treating those that individually read the full core remain separate problems.

## Replay

All 197 monotone upsets on one through four labeled coordinates, with 1,775 triggering edges. The replay checks both chain formulas, the sharp bound, and its equality classification. The central layer construction proves sharpness in all dimensions.

```js
const choose=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a};
const fact=n=>n<2?1:n*fact(n-1);
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let boards=0,edges=0,maxima=[];
for(let r=1;r<=4;r++){
 const m=1<<r,M=choose(r-1,Math.floor((r-1)/2));let max=0;
 for(let mask=0;mask<(1<<m);mask++){
  const f=Array.from({length:m},(_,x)=>mask>>x&1);
  if(f.some((x,i)=>x&&f.some((y,j)=>i!==j&&(i&j)===i&&!y)))continue;
  boards++;
  let G=0,S=0,T=0;
  for(let x=0;x<m;x++){
   const k=pc(x);G+=f[x]*(-1)**(r-k);
   for(let j=0;j<r;j++)if(x>>j&1&&!f[x^(1<<j)]&&f[x]){
    edges++;S+=(-1)**(r-k);
    T+=fact(k-1)*fact(r-k)*(-1)**(r-k)*choose(r-1,k-1);
   }
  }
  if(r*G!==S||fact(r)*G!==T||Math.abs(G)>M)throw Error("chain");
  if(Math.abs(G)===M){max++;if(!Array.from({length:r+1},(_,k)=>k).some(k=>f.every((a,i)=>a===+(pc(i)>=k))))throw Error("extremizer");}
 }
 maxima.push(max);
}
if(maxima.join()!=="1,2,1,2")throw Error("maxima");
console.log({boards,edges,maxima});
```
