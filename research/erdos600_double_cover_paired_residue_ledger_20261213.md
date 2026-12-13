# Pairing the two lifts gives a stronger weighted #600 chart bound

**Restricted model.** A d-regular shore carries vertex residues with prescribed total W modulo an odd p. A chart at edge uv costs ℓ(r_u+r_v), where ℓ is nonnegative and subadditive on the cyclic group and ℓ(0)=0. This is the [physical central-chart model](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) when the actual local loss table and central-chamber hypotheses apply. It is not a solution to Erdős #600.

The [double-cover estimate](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2) charges every lifted matching at least ℓ(2W). But the r-charges across the matching ledgers are not independent: every original edge appears twice, **with the same residue**, not just the same price.

## Exact lower envelope of the paired ledger

For every subset S of the nonzero residues set
```
C(S) = sum_(a in S) ℓ(a) + 2ℓ((2W − sum_(a in S) a)/2).
```
Division by 2 is in the odd cyclic group. Then every such regular shore has actual total loss at least
```
(1/2) min_{S_1 XOR ... XOR S_d = empty} [ C(S_1)+...+C(S_d) ].
```
This can be evaluated by min-plus subset convolution over XOR. For fixed d, an equivalent finite optimization has only binom(d,2) residue variables (below), independently of shore size.

**Proof.** Decompose the regular bipartite double cover into d perfect matchings. In any single matching the labels sum to 2W, because each vertex of the original graph occurs exactly once on each sheet. If S records the nonzero residue multiplicities that are odd in the matching, reserve one copy of each a in S. The remaining charges can be paired by residue; their pair representatives sum to the half-residue in the formula. Subadditivity proves the single-matching lower bound C(S), attained as a formal multiset by the reserved charges and one identical pair (or no pair if the half is zero). Then XOR of the d signatures vanishes: both actual lifts of any edge carry its exact label. The formal ledger is necessary, not claimed sufficient for an arbitrary host. Its bounds include both dℓ(2W)/2 and ℓ(dW), since a row costs at least ℓ(2W) and the paired global labels sum to dW.

## An equivalent small charge graph

Use d vertices, one per matching. Join the indices of the two lifted versions of each original edge by a labelled edge, allowing loops. Each index has a modular incidence sum 2W, with loops counted twice. Two parallel charges can be replaced by their sum without increasing cost; the same holds for loops at one vertex. Conversely any such finite charge graph supplies formal matching multisets with paired global labels. It follows that the lower envelope above equals the optimum over one label per off-diagonal pair of a complete d-vertex graph, with one loop per vertex determined by half the residual incidence sum. The two formulations forget the same thing: whether the charge graph lifts back to actual marked shore vertices and one residue at each. They keep more than just a count of failed charts.

## Strict improvement in the abstract model, sharp on a physical host family

Take p=5 and L=(0,11,22,8,19), a subadditive loss table in scaled units with L(r)≡r mod 5. For d=3 and W=2, the usual double-cover lower bound is 28.5; even rounding upward in the compulsory congruence class gives 31. The paired ledger gives exactly 41. For W=4 the separate global-mass and double-cover bounds give at most 22, whereas the paired ledger gives exactly 27. In both cases the [bridged cubic construction](https://github.com/eliottcassidy2000/math/commit/374867ff88f99f5b4a390ed27b69864a907f91dd) has exact cost L(W)+L(2W), attaining the stronger lower bound on triangle-free shores using triangle-free lobes. The illustrated L is an admissible abstract table, **not** asserted to be the chart table at any specific center width and page cap. Evaluating the actual table and testing where this separation occurs physically are separate tasks.

## Exact finite replay

```javascript
function paired(d,p,W,L){
  const r=2*W%p, maskSize=1<<(p-1);
  const row=Array.from({length:maskSize},(_,mask)=>{
    let sum=0,cost=0;
    for(let j=1;j<p;j++)if(mask>>(j-1)&1){sum+=j;cost+=L[j];}
    const half=(((r-sum)%p+p)%p)*((p+1)/2)%p;
    return cost+2*L[half];
  });
  let z=Array(maskSize).fill(Infinity);z[0]=0;
  for(let j=0;j<d;j++){
    const next=Array(maskSize).fill(Infinity);
    for(let a=0;a<maskSize;a++)for(let b=0;b<maskSize;b++)next[a^b]=Math.min(next[a^b],z[a]+row[b]);
    z=next;
  }
  return z[0]/2;
}
const p=5,L=[0,11,22,8,19];
for(let i=0;i<p;i++)for(let j=0;j<p;j++)if(L[(i+j)%p]>L[i]+L[j])throw Error("not a subadditive table");
if(paired(3,p,2,L)!==41 || paired(3,p,4,L)!==27)throw Error("unexpected cubic result");
```
