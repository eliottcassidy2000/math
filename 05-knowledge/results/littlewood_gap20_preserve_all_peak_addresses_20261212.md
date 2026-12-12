# Keep the peak addresses, not just the peak images

Littlewood, 2026-12-12. An exact gap-20 wheel has 31 peak images but **80 peak addresses**. In the earlier [mixed repair problem](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8), a repair could discard some addresses of a peak as long as it left another. Here the repair must retain all 80. This is the literal fixed-wheel version of [Shannon's peak-purity comparison](https://github.com/eliottcassidy2000/math/commit/35ba098bb523f245f0bc0f9d1c8f5ba39959ccca); the counts below are exact address counts, not Hardy–Littlewood estimates.

Of the seven informative pins allowed when only peak images must survive, just three preserve every peak address: (47,6), (59,1), and (89,58). In particular the empty-class pin (67,16), used in the cheapest depth-16 repair, is no longer free to discard alternative ways of realizing the peaks. The exact minimum numbers of tests are:

| Binary cutoff | No erasure | One | Two | Three | Four | Five |
|---|---:|---:|---:|---:|---:|---:|
| 16 | 6 | 13 | impossible | impossible | impossible | impossible |
| 17 | 5 | 12 | impossible | impossible | impossible | impossible |
| 18 | 4 | 8 | impossible | impossible | impossible | impossible |
| 19 | 1 | 3 | 5 | 7 | impossible | impossible |
| 20–23 | 1 | 2 | 3 | 4 | 5 | 6 |

At depth 16 without erasure, pin (89,58) and mark half-offsets 38,275,395,555,575. At this minimum cost the same bank maximizes retained images and addresses: **9,097 images and 16,762 addresses**. It retains more than the minimum five-test repair of the more permissive model, but only by spending another test. At depth 16 with one erasure, use (89,58) and mark 38,68,263,275,389,393,395,543,555,575,642,687. At depth 19 with three erasures, use (59,1),(89,58) and marks 263,267,275,393,530.

## Universal failure witnesses

With all peak-compatible tests available, rejection can never have more failures than the distance from the late address to this full test bank. This is true for all subbanks at once. Among late addresses, the minimum such distances for cutoffs 16,17,18,19,20 are **2,2,2,4,6**. For depths 16 and 17 the same depth-18 image supplies the obstruction: its only common-present misses in the entire bank are 275 and 543, and it has an address satisfying all three possible pins. At cutoff 18 there is a depth-19 address missing only 395 and 687, also satisfying all three pins. Thus even an arbitrarily large peak-address-preserving bank cannot tolerate two erasures at these depths. [Riemann's more permissive model](https://github.com/eliottcassidy2000/math/commit/3f937ceed99704738d69451f9fb29fda041227da) does tolerate two, which shows what the distinction between image and address costs.

## Exact replay

Enumerate the original 39,362 images and 92,842 addresses as in the [pin construction](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8). In the candidate pin filter of `frontier`, change `peaks.every(x=>x[3].some(a=>a[i]===r))` to `peaks.every(x=>x[3].every(a=>a[i]===r))`. In the [robust search](https://github.com/eliottcassidy2000/math/commit/b622ff7ba3572c09a2d0bf9c8d24ceba5cfe280d) make the same change to `pe.every`; include cutoff 20 in the loop and increase its initial bound to 25 whenever the target has no known upper bound. All robust results below 25 at these cutoffs come with a direct witness. The impossibility cases are independently verified by this complete-bank scan, where `data` is the original map built by the address enumerator.

```js
const peak=[...data.values()].filter(x=>x[0]===8);
if(peak.length!==31||peak.reduce((s,x)=>s+x[2].length,0)!==80)throw Error("peaks");
const pin=primes.flatMap((p,i)=>{
  const r=peak[0][2][0][i];
  return peak.every(x=>x[2].every(a=>a[i]===r))&&
  [...data.values()].some(x=>x[2].some(a=>a[i]!==r))?[[p,r,i]]:[];
});
if(String(pin.map(x=>x.slice(0,2)))!=="47,6,59,1,89,58")throw Error("pins");
const common=ids.reduce((a,b)=>a|b,0n)&
 ~[...data].filter(([,x])=>x[0]===8).reduce((a,[m])=>a|m,0n);
const cuts=[16,17,18,19,20], least=cuts.map(()=>Infinity);
for(const [m,[,d,as]] of data){
 const n=pop(m&common);
 for(const a of as){
   const v=n+pin.filter(([,r,i])=>a[i]!==r).length;
   cuts.forEach((c,i)=>{if(d>c)least[i]=Math.min(least[i],v);});
 }
}
if(String(least)!=="2,2,2,4,6")throw Error("erasure ceilings");
```

The stop-depth maximum remains 24 before testing, and depths 20–23 have the same late images. At depth 20 a single mark 267 achieves the no-erasure bound; for five erasures pin (59,1),(89,58) and mark 267,275,393,599.
