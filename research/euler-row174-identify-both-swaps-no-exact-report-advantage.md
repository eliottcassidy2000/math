# Recovering both seam flags costs one more than accepting the true row

On the [eight-million row-174 fixture](https://github.com/eliottcassidy2000/math/blob/97294f511f25bb83acfd662c76a9eb69159b8cd4/research/gilbreath-eight-million-two-seam-sharp-adaptive-noise-law.md), change the requested output: identify which of the four legal swap patterns (00,10,01,11) is present, rather than just accepting 00. Their row vectors are distinct, because the two local diagrams have disjoint support and each swap changes its own four cells. Every other row cell is fixed by the bands and parity. Thus this also computes the exact integer row for every compatible completion.

For t≥0 silent lies and e≥0 announced erasures, with enough distinct neutral partners, the adaptive upper bound is **3t+2+e**, for binary interval checks *and* exact sums, and it is exact for the tested ranges below. Consequently, in the tested ranges, the one-attempt exact-sum advantage at e=0 belongs to the centered decision task, not recovery. Lower bounds allow arbitrary endpoints and arbitrary exact interval sums.

**Upper bound.** Ask distinct neutral comparisons for the first flag until one value has occurred t+1 times. It must be correct. If u opposite reports occurred, those were all lies, so the second flag can be recovered by majority among at most 2(t−u)+1 further nonerased comparisons. The total is 3t+2−u, plus at most e erasures.

**Fixed finite audit (sharp for 0≤t≤7, 0≤e≤3).** Retain the lie cost of all four candidates in a state; stop only when at most one candidate remains. For this replay it suffices to prove the lower bound for exact reports, which dominate binary formats. The two direct types and the unique signed cross interval are the only possible informative query types on these four witness tapes. Grant unlimited instances of both direct types. The recurrence considers all truthful answers; for a lower bound omitting other adversarial answers only helps the observer. After each choice demand that *all* its response branches work.
```js
const C=[[0,0,1,1],[0,1,0,1],[0,1,-1,0]];
function possible(t,e,B){
 const M=new Map;
 function f(v,k,e,b){
  const costs=v.filter(x=>x<=t).sort((x,y)=>x-y);
  if(costs.length<=1)return true;
  if(b<=e||b<2*t-costs[0]-costs[1]+e+1)return false;
  const key=[...v,k,e,b].join(); if(M.has(key))return M.get(key);
  for(let i=0;i<2+k;i++){
   const K=k-(i===2),q=C[i];
   if(e&&!f(v,K,e-1,b-1))continue;
   if([...new Set(q)].every(x=>f(v.map((u,r)=>Math.min(t+1,u+(q[r]!==x))),K,e,b-1))){
    M.set(key,true);return true;
   }
  }
  M.set(key,false);return false;
 }
 return f([0,0,0,0],1,e,B);
}
for(let t=0;t<=7;t++)for(let e=0;e<=3;e++)
 if(possible(t,e,3*t+1+e))throw Error([t,e]);
```
The resource pruning selects the two currently feasible tapes of smallest lie cost. On distinct honest answers, the adversary chooses which tape spends a lie; shared answers cost neither. If the remaining query budget does not exceed the sum of both remaining lie allowances and the erasure budget, that pair can always share the transcript.

The result is finite for the actual row and sharp in those tested fault ranges, without a claim of infinite renewal.
