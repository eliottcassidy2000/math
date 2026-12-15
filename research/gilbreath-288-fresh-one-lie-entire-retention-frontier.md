# Complete fresh one-lie retention frontier, mod 192
The [fresh maximum-retention result](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md) leaves three retainable intervals of sizes 127,234,174, separated by the two known bad singleton placements. Both bad placements must always be rejected; outside the chosen retained set and those failures there is no promise.

| Read scheme | Budgets | Maximum retained |
|---|---|---|
| Adaptive | 0–2 / 3–4 / 5 / ≥6 | 0 / 174 / 408 / 535 |
| Fixed | 0–2 / 3–5 / 6–8 / 9–11 / ≥12 | 0 / 174 / 301 / 408 / 535 |

Any occupied interval may be filled for free. Keep one representative per occupied interval and both failures, then compress equal consecutive verdicts. All original reads restrict to thresholds or constants on alternating representatives, giving the lower bound even if repetitions were allowed. Conversely between adjacent opposite-verdict blocks in the full occupied intervals there are at least three distinct equivalent physical probes, by distance-three truncation. Three noisy responses determine their majority, so later uses of that threshold can be simulated without a fresh probe. For s=0,1,2,3,4 alternating cuts the fixed price is 3s (each adjacent unlike pair requires three dedicated separators). The exact adaptive prices are 0,3,5,5,6. The compressed two-pool certificate is:

```js
const costs=[];
for(let n=1;n<=5;n++){
 const all=(1<<n)-1,bad=all&10,good=all^bad,memo=new Map;
 const cuts=Array.from({length:n-1},(_,i)=>(1<<(i+1))-1);
 function win(a,b,k){
  if(!((a|b)&bad)||!((a|b)&good))return true;
  if(!k)return false;
  const key=[a,b,k].join();
  if(!memo.has(key))memo.set(key,cuts.some(m=>[m,all^m].every(r=>
   win(a&r,(b&r)|(a&(all^r)),k-1))));
  return memo.get(key);
 }
 costs.push(Array.from({length:7},(_,k)=>k).find(k=>win(all,0,k)));
}
if(costs.join()!=="0,3,5,5,6")throw Error(costs);
```

The key extra case is three changes: five adaptive reads retain the whole middle and larger outer intervals (234+174), rather than just the middle. With six fixed reads the two outer intervals are optimal (127+174); the failures belong to a single rejecting block. These are finite guard tradeoffs, not a bound on the prime wall.
