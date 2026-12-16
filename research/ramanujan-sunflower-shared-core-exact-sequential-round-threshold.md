# Only the unshielded erasures determine the exact batching threshold

An erasure-only sunflower has m≥2 disjoint private petals and s available shared flags. A center gives zero everywhere; a rival gives one on the core and on its own petal. There are e located erasures, no wrong bits, and sufficiently many private flags. Then:

- If s>e, query e+1 shared flags in one batch. The exact cost is e+1.
- If s≤e, the unrestricted cost is m+e. The fewest batches reaching it is **1+ceil((e−s)/2)**.
- Write g=e−s. For g>0, a round-optimal opening may read any number b∈[0,s] of shared flags. It must query exactly one flag in each private petal, except that when g is odd it may leave one private petal unopened. No private petal can get two flags in the opening. When g=0, reaching the optimum in one batch requires all s=e shared flags and one private flag per petal.

Thus parity is that of the **erasures beyond the common stock**, not that of the total erasure budget. For example with e=6 and s=3, the threshold is three batches instead of four and leaving a petal unopened is allowed. When m=1, the pair is resolved optimally in one batch by e+1 distinct flags. This is worst-case budgeting of an abstract observation game, not a statement about consecutive prime gaps.

## Proof

First, the unrestricted lower bound for e≥s follows by a potential adversary on the all-zero path. If a shared flag is queried, erase it. If a private flag is queried while e>s, erase it, retaining e≥s. When e=s, answer private queries with zero, eliminating one rival. Every move drops m+e by no more than one. When only one rival remains, it requires e+1 more reads because the adversary may erase its first e differing flags. The matching upper bound queries shared flags first, then sweeps private petals; if a live shared flag returns sooner the job is done. The bound e+1 when s>e is the single-pair lower bound and the shared-only upper bound. In one batch the exact optimum is min(s,e+1)+m·max(0,e+1−s), since each rival needs e+1 sampled differences from the center.

On a continuing first report every queried shared flag is erased. Remove its b reads and b erasures; the gap g remains the same. For positive g the [disjoint no-repeat proof](https://github.com/eliottcassidy2000/math/blob/93eaf8557553dee0f7eae0cb4df2121b027fe30d/research/ramanujan-sunflower-erasure-exact-sequential-round-threshold.md) transfers as follows. If private petals are left unopened, retain them at no additional erasure cost, forcing the full residual unrestricted lower bound. If all were opened, keep a cheapest petal by erasing its queries, if affordable; the continuation on one rival costs remaining erasures plus one, regardless of shared stock. If even the cheapest petal is unaffordable, the opening already costs more than m+e, since e−b≥g>0. These alternatives rule out any private count above one.

For the round lower bound when g≥2, the adversary keeps two petals using at most two private erasures after erasing the selected core, and answers zero elsewhere. The remaining state has gap at least g−2≥0; past reads plus its unrestricted optimum is still m+e. Induction reduces to g=0 (one batch) and g=1 (the fixed cost is strictly more than m+e by m−1). To establish parity rigidity, an unopened petal lets the adversary keep two with only one private erasure. Two unopened petals let it keep two for free. These lower bounds exclude respectively one unopened petal at positive even g and two at odd g.

Conversely, use an allowed opener with any b shared reads. If zero rivals survive, stop; if one survives, finish in one batch. If two or more survive, at least two private erasures were needed with none unopened, or at least one with one unopened. In the latter case g is odd, so reducing it by one lowers its exact round threshold by one. If the surviving gap is negative, there is enough core to settle in one batch within the original budget. Otherwise apply the inductive optimal policy. Any continuing response read that was neither erased nor private would have already resolved the binary outcome, so the costs compose with no hidden debit.

The [balanced opening recurrence](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md) was previously stated with a shared core; this gives the exact round endpoint rather than estimating the entire curve. The [physical-versus-folded atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/696aa70caba30fbbde91f04ccf54f2bff83553ad/abstract-concepts/shared-geodesics-preserve-pair-multicover-certificates.md) records a separate resource distinction: a shared bit is one physical contact, not one copy per rival.

## Replay (728 shared-stock instances)

```js
const memo=new Map;
function F(m,e,s,r){
 if(!m)return 0;if(!r)return Infinity;
 if(s>e)return e+1;
 if(r===1)return s+m*(e+1-s);
 const key=[m,e,s,r].join();if(memo.has(key))return memo.get(key);
 let best=Infinity;
 for(let b=0;b<=s;b++)for(let T=0;T<=m*(e-b+1);T++){
  const q=Math.floor(T/m),u=T%m;let worst=0;
  for(let k=1;k<=m;k++){
   const z=q*k+Math.max(0,k-m+u);
   if(z+b<=e)worst=Math.max(worst,F(k,e-b-z,s-b,r-1));
  }
  best=Math.min(best,b+T+worst);
 }
 memo.set(key,best);return best;
}
let checks=0;
for(let m=2;m<=9;m++)for(let e=0;e<=12;e++)for(let s=0;s<=e;s++){
 const g=e-s,r=1+Math.ceil(g/2);checks++;
 if(F(m,e,s,r)!==m+e||F(m,e,s,r-1)<=m+e)throw Error([m,e,s,r]);
 if(g>0)for(let b=0;b<=s;b++){
  const good=[];
  for(let z=0;z<=m;z++){
   let worst=0;
   for(let k=0;k<=Math.min(m-z,e-b);k++)
    worst=Math.max(worst,F(z+k,e-b-k,s-b,r-1));
   if(b+m-z+worst<=m+e)good.push(z);
  }
  if(good.join()!==(g%2?"0,1":"0"))throw Error([m,e,s,b,good]);
 }
}
if(checks!==728)throw Error(checks);
```
