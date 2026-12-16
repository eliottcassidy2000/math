# Exactly 1+ceil(e/2) batches reach the sequential erasure cost

Consider the [disjoint erasure-only sunflower](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md), with m≥2 petals, e located erasures, sufficient distinct flags, and no wrong answers. Every rival differs from the all-zero center exactly on its own petal. The adversary must be covered on every legal transcript. The unrestricted cost is m+e. The **least number of batches** attaining exactly m+e reads is **1+ceil(e/2)**. At that threshold, for positive even e the only possible opening has exactly one flag on every petal. For odd e one may either open on every petal or leave exactly one unopened. These are statements about the number of flags per petal; physical identities within a petal are interchangeable. A single petal needs only one batch, as does an erasure-free reader.

This complements the [fixed-r sharp asymptotic](https://github.com/eliottcassidy2000/abstract-structures/blob/fbdd5dfe5284b62a1643e125b73fbb4885672d60/abstract-concepts/sunflower-erasure-batches-all-round-asymptotic.md): driving the surcharge exactly down to e, rather than bounding its growth at fixed r, takes linearly many batches.

## The exact-cost opening cannot repeat a petal

At any residual state with M≥2 live petals and E≥1 erasures, the unrestricted lower bound is M+E. Return zeros and spend the first E erasures while a live answer on each petal is still required for a center certificate. The upper bound follows by repeatedly probing one live petal until it is eliminated or yields a one, then moving on.

Suppose the opening has T reads, with z unopened petals. If z>0, leave precisely those petals alive by answering opening flags truthfully with zero. The unrestricted continuation already needs z+E, and T+z≥M with equality only if the opening has no doubled petal. If z=0 and some petal got just one flag, erase that flag alone and return zeros elsewhere. The continuation on this one petal costs E, so T≤M. If every petal got at least q≥2 flags and q≤E, erase a cheapest full petal. Total cost is at least T+1+E−q, exceeding M+E since T−M+1−q≥(M−1)(q−1)>0. If q>E, the opening alone exceeds M+E. This proves the no-repeat opening without assuming a balanced policy.

## Upper bound, lower bound and parity

Use one flag per live petal, except when a single rival remains; in that case query its E+1 fresh flags in one batch. If k≥1 erasures retain k rivals, the residual budget drops by k and the sequential optimum accounting remains exact: M+(k+E−k)=M+E. A continuing branch with at least two rivals spends at least two erasures in that batch. A one-rival branch takes one extra batch. This yields the upper bound 1+ceil(E/2), with base case E=0.

For the lower bound, any reader attaining M+E cannot repeat a petal in the opening. On an all-zero transcript, keep any two rivals by erasing the flags asked on them, costing at most two erasures, and answer all other opening flags with zero. Unopened additional petals only make the residual problem harder. When E≥2, any continuing branch with live rivals must itself attain its residual unrestricted optimum: the successful live hits remove exactly one petal each, while failed reads spend exactly one erasure each, so total reads already spent plus residual sequential optimum remains M+E. Induction gives the asserted lower bound. The base E=1 needs two batches since fixed cost is 2M while M+1<2M.

If E is even and an opening leaves a petal unopened, the adversary can keep two for at most one erasure. Their remaining threshold is at least 1+ceil((E−1)/2), too high for the remaining E/2 batches. If E is odd and at least two are unopened, the adversary keeps that pair for free and again exceeds the round limit. Conversely, for odd E and one unopened petal, either only that single rival remains or keeping two uses at least one erasure; the general threshold then finishes within the remaining ceil(E/2) batches. Thus both allowed odd opening types achieve the optimum.

The argument uses disjoint physical carriers and a worst legal transcript, not the [private-randomness expected objective](https://github.com/eliottcassidy2000/math/blob/4f1fcbb6695119f997386693b12f4373eb83b46b/research/erasure-sunflower-randomized-expected-optimum.md). In the archived [square-sum reflection lift](https://github.com/eliottcassidy2000/math/blob/5bc3ea29025405f21f55cab619fefeddf37cbad1/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md), suppressing a physical endpoint does not remove its mate's frame; analogously, an unopened petal is still a live rival even if a grouped coverage count seems almost complete. This is an abstract read result, not a CRT endpoint or prime-gap proof.

## Replay: 242 (m,e) cases and their balanced openings

```js
function F(m,e,r,mem=new Map()){
 if(!m)return 0;
 if(!r)return Infinity;
 if(r===1)return m*(e+1);
 const key=[m,e,r].join();
 if(mem.has(key))return mem.get(key);
 let best=Infinity;
 for(let T=0;T<=m*(e+1);T++){
  const q=Math.floor(T/m),u=T%m;
  let worst=0;
  for(let k=1;k<=m;k++){
   const spent=q*k+Math.max(0,k-m+u);
   if(spent<=e)worst=Math.max(worst,F(k,e-spent,r-1,mem));
  }
  best=Math.min(best,T+worst);
 }
 mem.set(key,best);return best;
}
const memo=new Map();
for(let m=2;m<=12;m++)for(let e=1;e<=22;e++){
 const r=1+Math.ceil(e/2);
 if(F(m,e,r,memo)!==m+e||F(m,e,r-1,memo)<=m+e)throw Error([m,e,r]);
 const opts=[];
 for(let T=0;T<=m;T++){
  let worst=0,z=m-T;
  for(let k=0;k<=Math.min(T,e);k++)
   worst=Math.max(worst,F(z+k,e-k,r-1,memo));
  if(T+worst<=m+e)opts.push(T);
 }
 if(opts.join()!==(e%2?[m-1,m]:[m]).join())throw Error([m,e,r,opts]);
}
```
