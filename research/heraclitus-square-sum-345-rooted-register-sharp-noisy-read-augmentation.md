# The rooted 3–4–5 transfer needs eight comparisons to correct one wrong report

This extends the [unimodular node-to-edge encoding with roots 2,3,11](https://github.com/eliottcassidy2000/math/blob/7370058893142cccffa3561bfa6fc720e2986ce0/research/fermat-square-sum-odd-shell-primes-degree-25-euler-clock.md) and uses the [odd-cut comparison law](https://github.com/eliottcassidy2000/math/blob/dbcf3d0c7a5339ca6424de195a4edf37a79e5c56/research/littlewood-gilbreath-endpoint-register-sharp-error-erasure-repair.md) on the whole rooted register, not on just one parity query.

Take the three components of Q₁₂, 2–7–9, 11–5–4–12 and 8–1–3–6–10. Each read on one old square-sum edge is the XOR of its endpoints. Read absolute root bits 2,3,11; equivalently connect those three labels to an extra vertex 0 fixed at bit zero. Under Fermat's node-to-edge encoding these same root values are carried by the three marked new edges at labels 16,17,18, so the retained twelve reports represent the same data. The report graph on thirteen vertices is a tree. Additional reads are comparisons of distinct old labels, not new asserted square-sum edges.

**Sharp budgets.** To retain the entire twelve-bit state, one known erasure needs exactly two extra comparisons. One arbitrary wrong report (or two known erasures) needs exactly eight. Even with arbitrarily many extra comparisons of old labels, a wrong report together with one erasure is impossible without another absolute read.

Proof: two possible vertex assignments differ on a set not containing 0, and the set of disagreeing reports is exactly its cut. Conversely any such cut is realized by flipping precisely those labels. Thus the minimum Hamming distance is the graph's minimum nontrivial cut and must exceed 2t+e. For one erasure, all four leaves 8,9,10,12 must receive at least one new incidence, forcing at least two comparisons. The pairs 8–9 and 10–12 suffice: their tree return paths cover every base edge. For one wrong report all singleton cuts must have size at least three. The four leaves require two extra incidences apiece and the seven degree-two sites each require one, so at least ceil(15/2)=8 new edges are required, even if repeated reports are allowed.

Here are eight admissible comparisons:
```
9–12, 12–8, 8–10, 10–9;
1–2, 4–6, 5–7, 11–9.
```
The finite cut replay below checks all 4095 nonempty subsets of old labels; none has size less than three and exactly twelve cuts have size three. The lower bound and this certificate establish optimality. Finally the cut separating the ground from all old labels always has size three if the original absolute reads are unchanged. The assignments differing by a simultaneous flip of all old bits cannot then be separated with one wrong report plus one erasure, which requires distance four.

The local comparison costs 12+2=14 or 12+8=20 total reads. This 20 is a read count on a fixed register, **not** the square-sum height Q₂₀ at which disjoint physical routes appear. The exact connection is that both questions use the same named ports and lose information when the rooted boundary is forgotten; the noisy-read threshold here is a minimum cut rather than a conductance or a forced route.

```js
const T=[[0,2],[0,3],[0,11],[2,7],[7,9],[11,5],[5,4],[4,12],[8,1],[1,3],[3,6],[6,10]], one=[[9,8],[12,10]],
two=[[9,12],[12,8],[8,10],[10,9],[1,2],[4,6],[5,7],[11,9]];
const hist=E=>{
 const H={};
 for(let s=1;s<4096;s++){
   const side=i=>i===0?0:(s>>(i-1))&1;
   const w=E.reduce((d,[a,b])=>d+(side(a)^side(b)),0);
   H[w]=(H[w]??0)+1;
 }
 return H;
};
return [hist([...T,...one]),hist([...T,...two])];
```
