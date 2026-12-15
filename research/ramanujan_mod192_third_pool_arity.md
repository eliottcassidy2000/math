# Three-input pools buy a distinct new adaptive regime on the 288-gap chart

Normalize each of the four boundary labels to its threshold bit. A binary report may XOR up to three such bits. On the five ordered bands with alternating verdict, these reports, up to complement, realize **all** nonconstant subsets except the verdict itself. Indeed the nonzero differences between consecutive entries of any five-bit signature give its unique threshold set up to overall complement. Only the two alternating signatures use all four thresholds.

For 0≤e≤30 wrong reports, the exact adaptive verdict cost agrees with
```
ceil((12e+8)/5).
```
This is a finite result, not an all-budget formula. The first improvement over the [two-input all-budget law](https://github.com/eliottcassidy2000/math/commit/2ffac499329947fc1e487221356287676c6af9a9) occurs at **six lies**: 16 rather than 17 reports. There are no further adaptive gains from this menu for *locating* the band: the [binary localization lower bound](https://github.com/eliottcassidy2000/math/commit/98776aab2115a1cf4e724c10fe5f17d0bbbd4e59) already applies to arbitrary binary reports. If erasures are marked, s erasures add exactly s to the adaptive budget (retry them for the upper bound; erase the first s for the lower).

## Exact finite recurrence

Record each candidate's capacity as its remaining lies plus one, dropping it when that number reaches zero. If both verdicts remain but one candidate died, the exact verdict bit becomes legal on the residual state: its value at a dead candidate can be flipped. A pair of surviving opposite candidates forces the sum of their capacities minus one, so the residual cost is the sum of the two largest opposite capacities minus one. Before any death, split with any mask except the verdict or a constant. Either answer reduces at least one capacity, so minimizing the maximum child cost is acyclic. Permuting candidates within either verdict is a symmetry because the forbidden mask is solely the verdict. This is stronger than treating the problem as a four-band square: a triple pool can distinguish the two outer passing bands.

```js
const Q=Array.from({length:15},(_,i)=>i+1).filter(m=>m!==10);
const memo=new Map();
function cost(v){
 const a=[v[0],v[2],v[4]].sort((x,y)=>y-x);
 const b=[v[1],v[3]].sort((x,y)=>y-x);
 if(!a[0]||!b[0])return 0;
 if(!a[2]||!b[1])return a[0]+b[0]-1;
 const c=[a[0],b[0],a[1],b[1],a[2]], k=c.join();
 if(memo.has(k))return memo.get(k);
 let best=Infinity;
 for(const m of Q){
  const l=cost(c.map((v,i)=>v-((m>>i)&1)));
  if(1+l>=best)continue;
  const r=cost(c.map((v,i)=>v-1+((m>>i)&1)));
  best=Math.min(best,1+Math.max(l,r));
 }
 memo.set(k,best);return best;
}
for(let e=0;e<=20;e++)if(cost(Array(5).fill(e+1))!==Math.ceil((12*e+8)/5))throw Error(e);
```

## Distinct fixed logical menu

Unlike the [repetitions-allowed fixed formulas](https://github.com/eliottcassidy2000/math/commit/be28b718f6fd8b97a765e83c68bb755cb51645db), a bank with no repeat among the **14 numerical signatures** has the following exact frontier. Physical raw labels can still be reused.

| Required distance | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Verdict | 2 | 3 | 5 | 7 | 9 | 11 | 14 |
| Locate | 3 | 4 | 6 | 7 | 9 | 11 | 14 |

The full set of all 15 nonzero boundary forms has distance 8 at every pair. Removing the verdict form leaves distance 7 across verdicts, 8 within either verdict. So distance ≥8 is impossible here. The table follows by checking the 16,384 subbanks; exact replay:
```js
const best=Array.from({length:2},()=>Array(8).fill(99));
for(let x=0;x<(1<<Q.length);x++){
 const bank=Q.filter((_,j)=>(x>>j)&1);
 let v=99,w=99;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
  const d=bank.filter(m=>((m>>i)^(m>>j))&1).length;
  w=Math.min(w,d);if((i^j)&1)v=Math.min(v,d);
 }
 for(let d=0;d<=v;d++)best[0][d]=Math.min(best[0][d],bank.length);
 for(let d=0;d<=w;d++)best[1][d]=Math.min(best[1][d],bank.length);
}
if(String(best)!=="0,2,3,5,7,9,11,14,0,3,4,6,7,9,11,14")throw Error(best);
```
