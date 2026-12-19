# Two dyadic depths: the smallest one-error physical read bank

Take a certified binary seed along one residue chain modulo s=2^k. There are r unknown cells at indices 1,...,r in chain coordinates, bracketed by known zeros at 0 and r+1. Read physical endpoint XORs at depths s and 2s, with both endpoints in this clipped chain, and no repeated physical read. If r>=2, correcting one wrong answer (or two flagged erasures) requires exactly **ceil(3(r+1)/2)** reads, and the optimum is constructive. The full bank has minimum distance three, so it cannot correct one wrong answer plus one erasure. At r=1 the full bank has distance two instead.

This extends the [named optimal noiseless bank](https://github.com/eliottcassidy2000/math/blob/2160db3b33cbd42c793cb3c2a10293bd6e247192/research/hardy-gilbreath-seam-rank-binary-decimation.md) to a different fault model: a basis is not a fault-tolerant bank. The [spanning-forest readout](https://github.com/eliottcassidy2000/math/blob/b6348cefbc8375021195d55230a4c7850f8b5b40/research/littlewood-gilbreath-overlapping-dyadic-cold-certificates.md) identifies which comparisons are forced in the noiseless case.

## The physical graph and its cuts

Because the depths are powers of two, the read at either depth is precisely XOR of the two physical endpoints. Merge the known-zero ends into a ground vertex, preserving parallel comparisons as distinct physical reads. The available multigraph is the path square on 0,...,r+1 with its two ends identified; edges of lengths one and two are the two depth banks. For any read subset, the distance between two answer words equals the size of the cut of the support on which their seed differences are 1. Since the ground is fixed, all nontrivial cuts are tested. Consequently minimum code distance is the edge connectivity of the chosen graph. This counts physical reads even when two distinct edges have identical answers.

Distance three requires minimum degree three on all r+1 vertices, ground included, so at least ceil(3(r+1)/2) reads. It also suffices for correcting one wrong bit or two erased bits. The full bank has a degree-three vertex at chain position 1 when r>=2, giving the upper distance bound.

## Optimal geometric banks

**Even r.** Keep all length-two reads. Delete the length-one edges (2,3),(4,5),...,(r−2,r−1) and keep the others. The even and odd chains each become a cycle with the ground, by using the two appropriate end reads; the cycles share just the ground. There is a matching of r/2 retained rungs between the nonground vertices of the two cycles. A cut that splits both cycles has at least four edges. A cut splitting just one has two cycle edges and at least one rung. The count is exactly ceil(3(r+1)/2). For r=2 the cycles are two-edge parallel cycles, so the same proof applies.

**Odd r>=3.** Keep all length-two reads except (0,2). Delete the length-one edges (3,4),(5,6),...,(r−2,r−1). The ground and vertex 1 are connected by three internally disjoint paths: their direct edge; the rest of the odd chain closed at its far end to ground; and the even chain, connected to 1 by (1,2) and to ground at its far end. The two nondirect paths have equally many internal vertices and the retained rungs form a matching between them. If the cut separates the two shared vertices, it cuts all three paths. If those vertices agree, a nonempty cut meets at least one internal path; it either cuts both paths at least twice or cuts one path twice and a rung. This bank is cubic, so its size is exactly 3(r+1)/2.

The argument applies independently to multiple clipped residue chains with separately grounded known endpoints. With this read menu there are no cross-chain reads, so the optimum one-error bank is the sum of the chain optima; a single-cell chain alone prevents global distance three. This is a theorem about certified binary seed coordinates, not actual integer cooling.

## Replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let r=1;r<=18;r++){
 const all=[],bank=[];
 for(let d=1;d<=2;d++)for(let i=0;i+d<=r+1;i++){
  const j=i+d,edge=[i,j===r+1?0:j];all.push(edge);
  const skip=(r%2===0)? d===1&&i>=2&&i<=r-2&&i%2===0 :
   (d===2&&i===0)||(d===1&&i>=3&&i<=r-2&&i%2===1);
  if(!skip)bank.push(edge);
 }
 const dist=E=>{let m=Infinity;for(let t=1;t<1<<r;t++){
  const z=t<<1;
  m=Math.min(m,E.filter(([i,j])=>((z>>i)^(z>>j))&1).length);
 }return m};
 if(dist(all)!==(r===1?2:3))throw Error('full');
 if(r>=2&&(dist(bank)!==3||bank.length!==Math.ceil(3*(r+1)/2)))throw Error('bank');
 if(r<=7&&r>=2){
  const cuts=Array.from({length:(1<<r)-1},(_,j)=>(j+1)<<1)
   .map(z=>all.reduce((c,[i,j],k)=>c|((((z>>i)^(z>>j))&1)<<k),0));
  for(let b=0;b<1<<all.length;b++)if(pop(b)<bank.length&&cuts.every(x=>pop(x&b)>=3))throw Error('lower');
 }
}
```
