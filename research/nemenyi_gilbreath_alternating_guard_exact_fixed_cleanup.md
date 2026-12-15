# Exact fixed cleanup cost after an alternating guard has decided

A named raw label in the [mod-192 collar](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) is a threshold on an ordered band. Work with any number of initially alternating verdict bands, repeated named thresholds, and a budget e of wrong reports. A completed adaptive guard has determined the verdict, but we may want the exact band. The [adaptive cleanup guarantee](https://github.com/eliottcassidy2000/math/blob/949e4cc7db1f196909a10c25f7b51ce012eee9b1/research/gilbreath-ordered-prime-label-guards-many-bands-fault-laws.md) is e more informative reads. Here is the exact cost when the cleanup reads must all be chosen in **one batch**, after seeing the guard transcript.

For a given transcript let x₁<…<x_k be its surviving bands, d(x_i) their counts of disagreements with the received nonerased reports, and u_i=e−d(x_i) the remaining lie budgets. Let s be the remaining budget of marked erasures. For k=1 the cost is zero. Otherwise the exact new batch length is
```
Σ_{i=1}^{k−1} (u_i+u_{i+1}+s+1).
```
This is local to a given terminal transcript, not a two-batch optimum for deciding the original guard.

Two codewords at Hamming distance Δ admit a common completion when Δ≤u_i+u_j+s: erase up to s differences, and distribute the rest between the disjoint lie allowances. To separate adjacent survivors i,i+1, every distinguishing threshold must lie in their particular gap; these menus are disjoint across successive pairs. So the indicated allocation is necessary. Conversely, choose exactly that many copies of one threshold per gap. Nonadjacent survivors differ throughout every enclosed gap, so their distance includes u_i+u_j+s+1, possibly more. Hence the same bank suffices. Off-alphabet wrong reports may be mapped to a binary reply in the named-label model; for the lower bound binary replies alone already suffice.

## Worst possible transcript

Each gap between survivors contains an opposite-verdict band with at least e+1 discrepancies. Inside that gap the path of discrepancy counts must take at least 2+u_i+u_{i+1} unit steps. But the sum of all read counts with cuts between the extreme survivors is at most d(x₁)+d(x_k): the true bits at the extremes disagree on each such cut, and precisely one extreme disagrees with its recorded reply. Combining gives Σ(u_i+1)≤e+1. This also proves the known adaptive bound: a cut between survivors reduces Σ(u_i+1) by at least one on either nonerased reply, so at most e+s further reads suffice with erasures. The partially spent transcript, not just a count of surviving bands, is the needed mark.

For k=2 the exact batch cost is ≤e+s. For k≥3, writing r=k−1, it is ≤2e+r(s−1), with 2≤r≤e. Thus the worst one-batch cost is:

| faults remaining at the second stage | worst over all terminal transcripts |
|---|---:|
| e=0 (any s) | 0 |
| e=1 | 1+s |
| e≥2, s=0 | 2e−2 |
| e≥2, s≥1 | e(s+1) |

Here e still denotes the original lie budget; the actual remaining lie budget varies by survivor. Only s denotes a common remaining budget. Sharpness follows from three explicit transcript profiles. A level jump of +b or −b across a particular cut means repeating it b times with a response chosen to give that direction. The displayed first disagreement count is the sum of magnitudes of downward jumps, so no hidden constant reads are needed.

- Three bands with counts (1,e+1,e) leave two survivors and cost e+s.
- Five bands with counts (e,e+1,2,e+1,e) for e≥2 leave budgets (0,e−2,0), hence cost 2e−2+2s. This attains the five-band worst for every s≥0 and e≥2.
- With 2e+1 bands, alternate discrepancy counts e,e+1,…,e. All e+1 survivors have spent their lies. There are e separate gaps and each must receive s+1 copies, attaining e(s+1). These profiles can all occur along a guard decision path, for example when the indicated fixed prefix is asked before a fallback full decision tree.

In particular, on the five-band collar with e≥3 and no erasures, some terminal verdicts need 2e−2 more reads in a fixed batch, while no terminal verdict needs more than e adaptive reads. These are prices of *adding exact band identification to a given decision*, not a claim that an optimal full guard needs this extra cost. Fresh physical labels and pooled XOR observations require separate menus and fault models.

## Exhaustive five-band check

Enumerate the two reply multiplicities at each of the four cuts with total at most 2e. This bound loses no worst-case transcript: cuts outside the extreme survivors only raise a common discrepancy on the surviving interval when their replies are wrong, and can be discarded after restricting to that interval; within the interval the extreme-disagreement bound gives ≤2e. The theorem supplies the general answer independently of this small replay.
```js
for(let e=0;e<=5;e++){
  const max=[0,0,0],n=5,t=Array(8).fill(0);let leaves=0;
  function visit(i,b){
    if(i<8){for(let x=0;x<=b;x++){t[i]=x;visit(i+1,b-x);}return;}
    const d=[t[1]+t[3]+t[5]+t[7]];
    for(let j=0;j<n-1;j++)d.push(d[j]+t[2*j]-t[2*j+1]);
    const ok=d.map((v,j)=>[v,j]).filter(([v])=>v<=e);
    if(ok.length<2||ok.some(([,j])=>j%2!==ok[0][1]%2))return;
    leaves++;
    const u=ok.map(([v])=>e-v);
    if(u.reduce((a,v)=>a+v+1,0)>e+1)throw Error('capacity');
    for(let s=0;s<=2;s++){
      const b=u.slice(1).map((v,j)=>v+u[j]+s+1).reduce((a,v)=>a+v,0);
      max[s]=Math.max(max[s],b);
    }
  }
  visit(0,2*e);
  // The 5-band fixture attains general maxima for s=0 or 1.
  // At s=2 it can use at most three survivors (two cut gaps).
  const want=e===0?[0,0,0]:e===1?[1,2,3]:[Math.max(e,2*e-2),2*e,2*e+2];
  if(max.some((v,j)=>v!==want[j]))throw Error([e,max,want]);
  console.log(e,leaves,max);
}
```
