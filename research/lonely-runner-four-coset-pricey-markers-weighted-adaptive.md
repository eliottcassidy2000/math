# The noisy four-coset seam with costly distinguishing markers

The [unit-price mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/59262a3b33a88de659623487e286e754965289b6/research/lonely-runner-four-coset-mixed-fault-exact-all-budgets.md) separates adaptive from fixed reads. Here the two markers 02 and 13 cost c≥1 per read and all eight other physical cells cost one. For every number s of flagged erasures, the optimal costs in the following regions are exact:
```
decision (2t+s+1)c+2   if (t,c) fits (0,c≥2), (1,c≥4), or (2,c≥5);
counts   (2t+s+1)c+3   if (t,c) fits (0,c≥1), (1,c≥3), or (2,c≥3).
```
These are statements for real prices c in the given ranges, not just integer prices. For arbitrary t and s both displayed expressions remain lower bounds, with no assertion of matching upper bounds beyond the listed regimes. The same physical tables allow exact clean decision costs at arbitrary unequal prices.

## Weighted lower bound

There are two special disjoint blocks, marked by 13 and 02 respectively. Within either block take a row and a companion differing **only** at its marker. After the algorithm's first probe, choose one of these blocks that probe does not touch. Respond truthfully as the base row off its marker. At the marker erase the first s requests, then give t copies of the companion's value, then the base value. A policy must spend at least 2t+s+1 on this marker before it can separate the pair: through the t-th base reply both rows are still compatible. The realized input is the base row, which has spent exactly t wrong replies on those companion reports.

For decision choose the unmarked nonzero row as base. The zero row is also compatible with this transcript until the policy reads a cheap pivot in the selected block. Together with the first probe outside that block this costs at least two units extra, whether the first probe was cheap or a different marker. For counts choose the central base signature in that block with value 32 on its three supported columns. Besides the marker companion, there is a separate neighbor differing only on each cheap pivot. Those two neighbors have spent exactly the same t lies at the marker until their respective pivots are read. The first probe outside plus the two pivots cost at least three. This gives the lower bound without assuming independent fault budgets in the blocks.

## Upper bound, price extrapolation and erasures

The clean tree in [the four-probe replay](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md) tries the two expensive blocks first using cheap pivots. If one hits, decision needs its marker and counts needs its marker and the other cheap pivot. The last two blocks use no markers. This gives the t=0 cases.

For t=1,2 the finite minimax below constructs an optimal tree at the left endpoint c₀ of each listed range, with budget (2t+1)c₀+d, d=2 or 3. Every path uses at most 2t+1 markers: this is immediate when c₀>d. In the counts cases c₀=d=3, a path with 2t+2 markers has no cheap read but cannot identify a row, since every pair of values at the two markers is shared by at least two signatures. Thus raising c preserves the same affine bound: the cost of every leaf increases by at most (2t+1)(c−c₀). To handle any s flagged erasures, rerun the same physical query after an erasure; each adds at most c and spends no lie. This reaches the lower bound in every listed region.

## Clean decision with arbitrary prices

Let a_i be the cheapest pivot in each of the four blocks (a pivot has the same nonzero bit on every member of its block and zero outside) and b_i be the price of its special marker, zero for the two blocks without one. The exact answer is
```
min_π max(Σ a_i, max_i[Σ_(j at or before i in π) a_j + b_i]).
```
The optimum orders blocks by decreasing b_i. For the matching lower bound, order blocks by their first pivots on the all-zero transcript. The base unmarked row in block i follows that transcript up to its first pivot, and still requires its marker to distinguish the companion. This adds the same tail b_i even if a policy paid it early. Conversely query cheapest pivots in that order and the marker only after its block hits. Swapping adjacent inverted tails proves the sorted order is optimal.

## Exact weighted replay

Coordinates are ordered 00,01,02,03,11,12,13,22,23,33. These are the actual rows of the arithmetic tensor (already enumerated in the linked note). A verifier can give itself a Kleene index as before; here the separate decreasing measure is remaining **cost**, not number of signatures.

```js
const R=[[[1,0,0,0,0,0,1,1,0,0],[0,0,0,1,0,1,0,0,0,0],[0,0,1,0,1,0,0,0,0,1],[0,1,0,0,0,0,0,0,1,0],[0,0,0,0,0,0,0,0,0,0],[1,0,0,0,0,0,0,1,0,0],[0,0,0,0,1,0,0,0,0,1]],[[96,0,0,0,0,0,32,32,0,0],[0,0,0,32,0,32,0,0,0,0],[0,0,32,0,32,0,0,0,0,32],[0,32,0,0,0,0,0,0,32,0],[0,0,32,0,96,0,0,0,0,32],[32,0,0,0,0,0,32,32,0,0],[32,0,0,0,0,0,32,96,0,0],[0,0,32,0,32,0,0,0,0,96],[0,0,16,0,32,0,0,0,0,32],[0,16,0,0,0,0,0,0,16,0],[32,0,0,0,0,0,16,32,0,0],[0,0,0,16,0,16,0,0,0,0],[16,0,0,0,0,0,16,16,0,0],[0,0,16,0,16,0,0,0,0,16],[0,0,0,0,0,0,0,0,0,0],[16,0,0,0,0,0,0,16,0,0],[0,0,0,0,16,0,0,0,0,16]]];
for(const [mode,t,c,d] of [[0,1,4,2],[0,2,5,2],[1,1,3,3],[1,2,3,3]]){
 const A=R[mode],P=A[0].map((_,j)=>j===2||j===6?c:1);
 const C=P.map((_,j)=>[...new Set(A.map(r=>r[j]))].map(v=>A.reduce((m,r,i)=>m|(r[j]===v?1<<i:0),0)).concat(0));
 if(mode===1&&A.some((r,i)=>!A.some((q,j)=>i!==j&&q[2]===r[2]&&q[6]===r[6])))throw Error("marker-only check");
 const memo=new Map();
 function run(b,S){
   const U=S.reduce((a,x)=>a|x,0);if(!(U&(U-1)))return true;if(b<1)return false;
   const key=b+"|"+S.join();if(memo.has(key))return memo.get(key);
   const ok=C.some((V,i)=>b>=P[i]&&V.every(x=>run(b-P[i],S.map((q,j)=>(q&x)|((S[j-1]??0)&~x)))));
   memo.set(key,ok);return ok;
 }
 const S=[(1<<A.length)-1,...Array(t).fill(0)],B=(2*t+1)*c+d;
 if(!run(B,S)||run(B-1,S))throw Error([mode,t,c,B]);
}
```

Three archive transfers: [the marked arithmetic seam](https://github.com/eliottcassidy2000/math/blob/0985fb52922d18a0a48ef85a24f2f0436189519e/research/lonely-runner-four-coset-tensor-smith-dyadic-loss.md) separates information loss from query cost; [phase-cut scheduling](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggests ordering blocks by the tail that must still be paid; and [the marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) suggests designing an adversary using actual physical neighbors, not a count of signatures. This is a finite decoder theorem, not a lonely-runner gate clearance.
