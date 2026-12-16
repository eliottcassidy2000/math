# A shared core translates the entire erasure-only batching curve

The [exact round threshold](https://github.com/eliottcassidy2000/math/blob/29af630294acc6b065bf6874abc710459bc3450a/research/ramanujan-sunflower-shared-core-exact-sequential-round-threshold.md) reaches the unrestricted optimum after replacing e by e−s. That shift holds for **every** point of the batching frontier, including with short or uneven private stocks.

Let G_r be the cost of deciding the center versus any rival in at most r≥1 batches, with m≥1 petals, e located erasures, no wrong bits, and s shared flags. Assume each petal together with the shared core has at least e+1 flags. If s>e, G_r=e+1. If s≤e, put g=e−s. For every r,
[
 G_r=s+F_r(m,g),
]
where F_r is the [disjoint-petal cost](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md). Private stocks can be as small as g+1. For example, eight petals, six erasures, and three shared flags cost 35, 15 and 14 reads with one, two and three batches, respectively. The three-batch cost 14 is unrestricted-optimal.

## Proof

The upper bound puts all s shared flags in the opening batch, alongside an optimal disjoint first batch for g erasures. A surviving shared report decides the answer. Otherwise the whole shared core was erased and the disjoint policy sees at most g private erasures. The one-batch lower bound is immediate by meeting distance e+1 for every center–rival pair: it is optimal to include all s shared flags.

Induct on r for the lower bound. An arbitrary first batch reads b shared flags and private counts h_i, with total private count T. Let q be the smallest h_i and S_k the sum of the k cheapest counts. The adversary erases all b shared flags and returns only zeros or erasures on private flags.

If q≤g, take any k≥1 with S_k≤g and retain the k cheapest rivals by erasing their full private openings. All zero-opened rivals must also remain; when k is smaller than their number, take all of them at the same erasure cost zero instead. The residual shared quantity is s−b, with private erasure surplus g−S_k. The private-stock feasibility condition is inherited, because every surviving petal's queried flags were erased. By induction the tail costs at least s−b plus the corresponding disjoint continuation. Maximizing over k yields at least s plus the cost of that opening's disjoint optimization. Opens larger than g+1 on a single private petal cannot improve this lower bound: truncating them to g+1 leaves the affordable survivor sets unchanged and only reduces T.

If q>g, there may be no such disjoint continuation. If affordable, keep a cheapest rival by erasing all q of its private flags; the remaining single-pair test costs at least e−b−q+1. Otherwise even the opening must be paid. Thus the total is at least
[
 b+T+max(0,e-b-q+1) ge s+m(g+1) ge s+F_r(m,g).
]
The middle inequality uses T≥mq and q≥g+1. Hence an opening cannot profit by replacing the common stock with an overly large private prepayment. This proves the formula for the full range. The s>e case follows by selecting e+1 common flags, with the matching single-pair lower bound.

The replay enumerates all labelled allocations on 1,120 unequal-stock examples, including the minimal feasible private stock. This prices an abstract observation model, not an arithmetic cover or prime occurrence.

```js
const memo=new Map();
function brute(A,e,s,r){
 if(!A.length)return 0;
 if(!r)return Infinity;
 const key=[A.join(','),e,s,r].join('/');if(memo.has(key))return memo.get(key);
 let best=Infinity;
 const open=(b,h)=>{
  if(h.length<A.length){for(let j=0;j<=A[h.length];j++)open(b,[...h,j]);return;}
  const cost=b+h.reduce((a,d)=>a+d,0);if(cost>=best)return;
  let worst=0;
  if(b<=e)for(let z=0;z<2**A.length;z++){
   let used=b,R=[],ok=true;
   for(let i=0;i<A.length;i++){
    if((z>>i)&1){used+=h[i];R.push(A[i]-h[i]);}
    else if(!h[i])ok=false;
   }
   if(ok&&used<=e)worst=Math.max(worst,brute(R,e-used,s-b,r-1));
  }
  best=Math.min(best,cost+worst);
 };
 for(let b=0;b<=s;b++)open(b,[]);
 memo.set(key,best);return best;
}
let n=0;
for(let m=1;m<=3;m++)for(let e=0;e<=4;e++)for(let s=0;s<=e+1;s++)for(let r=1;r<=4;r++)for(let z=0;z<2**m;z++){
 const g=Math.max(0,e-s),A=Array.from({length:m},(_,i)=>s>e?((z>>i)&1):g+1+((z>>i)&1));
 const want=s>e?e+1:s+brute(Array(m).fill(g+1),g,0,r);
 if(brute(A,e,s,r)!==want)throw Error([m,e,s,r,z]);n++;
}
if(n!==1120)throw Error(n);
```
