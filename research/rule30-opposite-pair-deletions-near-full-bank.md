# Dyadic pair deletions near the full Rule 30 bank

The [exact worst-phase lag result](https://github.com/eliottcassidy2000/math/blob/bf2186fc8d266f6dffe727567518024608e65c12/research/rule30-worst-phase-lag-exact-fixed-rate.md) proves that the indicator B of disagreement at lag 65535 is disjoint from its translate by 32768. Thus if one deletes k classes in ceil(k/2) groups, each group an opposite pair or a singleton, no phase can lose more than ceil(k/2) disagreements at either of the two worst lags. At every other lag the full distance is at least 24420, and at most k disagreements can be lost. Therefore these simple deletions of k distinct classes retain distance at least
```
min(16339−ceil(k/2), 24420−k).
```
In particular the first expression wins for all k≤16163. This is a constructive upper bound on the number of reads to tolerate faults near the full-bank limit, not an assertion that the displayed tradeoff is optimal.

The quotient does give an exact *two-group* strength. Collapse opposite slots by putting O(u)=B(u)+B(u+32768), a binary word on 32768 sites. Its minimum overlap over nonzero shifts is **7072**, attained at shift 3 (and possibly others). Thus deleting any two distinct full opposite pairs attains the maximum loss of two at no fewer than 7072 translated starting phases per quotient period. A direct exhaustive integer check is:

```js
// B from the linked worst-lag verifier.
const h=32768, O=Array.from({length:h},(_,i)=>B[i]+B[i+h]);
const support=O.flatMap((b,j)=>b?[j]:[]), C=new Uint32Array(h);
for(const i of support)for(const j of support)C[(j-i)&(h-1)]++;
if(C[3]!==7072||C.slice(1).some(x=>x<7072))throw Error('overlap');
```
No general optimum is claimed for k≥5. The tradeoff is about fixed distinct-offset banks, not the adaptive budget or Gilbreath’s conjecture.
