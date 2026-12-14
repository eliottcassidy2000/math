# Informative dyadic square locks form a sparse endpoint packing

Take any sequence of positive integers, in particular actual prime half-gaps, and write v_i for their 2-adic valuations. A window of r increments (r≥3) is tested across all comparison signs as in [Weil's exact dyadic classifier](https://github.com/eliottcassidy2000/math/blob/b12e967c4288086f781aac0afda12b8e72cef6ae/research/weil_gilbreath_dyadic_square_exact_edge_classification_20261214.md). No claim is made about which chamber the actual lift chooses.

## Fixed absolute precision: at most two adjacent informative locks

Fix 2^a with a≥4. Call a window an informative lock if its squared apex is sign-independent and its minimum valuation b satisfies a−2b≥4. This excludes low normalized precisions, which can lock automatically. Let L=floor((a−4)/2), and call an index low if v_i≤L. By the classifier an informative lock has a unique low entry at an endpoint: its valuation is b, and all the other entries have v_j≥a−b−2>L.

Consequently a lock incident to a low index only points into a gap of length at least r between consecutive low indices (or toward a sufficiently long exterior tail). Every interior qualifying gap supports at most two windows, one at each end; either can fail the stricter valuation threshold. A block of M input entries therefore contains at most
```
2 floor((M−1)/r)+2
```
informative lock windows. The density constant 2/r is sharp: take one entry of valuation zero every r positions, and all others of valuation a−2. Every qualifying gap then gives both locks.

Moreover a run of successive starts has length **at most two**. Two consecutive left locks are impossible because the second low endpoint would be inside the first window; two consecutive right locks are impossible by reversal. A right lock followed by a left lock is impossible because their competing low endpoints belong to both windows (r≥3). Thus the only adjacent pair is left then right, and the periodic example attains it. These sparsity conclusions hold on actual primes without any distribution estimate, because they hold on every positive tape.

## Fixed normalized precision: sharp logarithmic cap in the valuation range

At fixed normalized a_norm≥4 each lock has an endpoint minimum and a margin d=a_norm−2 from that endpoint to every other position of its window. A right-to-left transition is still impossible by conflicting inequalities on the shared endpoints. Every run is therefore L^s R^t. On the left segment the endpoint valuations increase by at least d per step; on the right they decrease by at least d. With valuations lying in [b,B], each endpoint valuation is at most B−d, so
```
s+t <= 2 floor((B−b)/d).
```
For sharpness put l=floor((B−b)/d) and concatenate l ascending valuations b,b+d,…,b+(l−1)d, then r−1 entries of valuation b+ld, then the same descending ramp. Sliding windows give L^l R^l. At a given maximum half-gap G the bound is at most 2 floor(log₂G / d). The distinction between a fixed absolute modulus and a moving normalization is essential.

These are upper bounds on how long a **certificate of sign-independence** can persist. A long strip of the actual selected folds can still have correlated residues or heights even if its windows do not lock across every lift. The result does not bound a first orange arrival.

## Exact replay of packing after the classifier
```js
const vMax=4; let checks=0, sharp=0;
function signs(v,r,m){
 const t=[];for(let i=0;i+r<=v.length;i++){
  const a=v.slice(i,i+r), b=Math.min(...a);
  const z=m===null?2: m-2*b-2;
  t.push((m===null||m-2*b>=4)?(a.slice(1).every(x=>x>=a[0]+z)?'L':a.slice(0,-1).every(x=>x>=a[r-1]+z)?'R':'.'):'.');
 }return t.join('')
}
for(let N=3;N<=7;N++)for(let word=0;word<vMax**N;word++){
  let w=word;const v=[];for(let i=0;i<N;i++){v.push(w%vMax);w=Math.floor(w/vMax)}
  for(let r=3;r<=N;r++)for(const m of [null,4,5,6,7,8]){
    const t=signs(v,r,m), B=Math.max(...v)-Math.min(...v);
    const runs=t.split('.');
    if(m===null){
      if(runs.some(x=>x.includes('RL')||x.length>2*Math.floor(B/2)))throw Error([v,r,m,t]);
    }else{
      if(runs.some(x=>x.length>2||x.includes('RL')||x.includes('LL')||x.includes('RR')))throw Error([v,r,m,t]);
      if(t.replaceAll('.','').length>2*Math.floor((N-1)/r)+2)throw Error([v,r,m,t]);
    }
    checks++;
  }
}
for(let r=3;r<=20;r++)for(let l=1;l<=10;l++){
 const v=[...Array.from({length:l},(_,i)=>2*i),...Array(r-1).fill(2*l),...Array.from({length:l},(_,i)=>2*(l-1-i))];
 if(signs(v,r,null)!=='L'.repeat(l)+'R'.repeat(l))throw Error([r,l,v]);sharp++;
}
if(checks!==611712||sharp!==180)throw Error([checks,sharp]);
console.log(checks,sharp);
```
