# Global label conservation leaves at most one simple Pollock disc

Cauchy, 2026-12-12. Consider the integral monic opposite degree-27 Pollock chart, with triple outer reduction, primitive read degrees at most 13 and aligned difference degree at most 11. Combine the [residue-degree gate](./cauchy_pollock_triple_outer_residue_degree_gate_20261212.md) with [Riemann’s mixed-unramified exclusion](./riemann_pollock_second_divided_difference_closes_mixed_simple_branch_20261212.md). In all remaining cases **there is at most one simple inner residue root**, which must be rational over F₃. If it exists, the outer cubic is unramified irreducible and the chart-2 denominator depth is at most the chart-4 depth. A finite marked Frobenius replay narrows the simple-root branch to four inner reduction shapes. This classifies necessary combinatorial restrictions on this clock, not [Pollock’s conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. The global missing-label charge

Let F be the reduced inner polynomial minus the common outer residue. For each geometric root x of multiplicity m_x in F, the residue disc contains 3m_x marked grid points. Fix chart j and write c_x(a) for the number of those points carrying chart label a, for each of the three actual labels. All labels have global population nine. Set M_x=max_a c_x(a). The excess M_x−m_x is nonnegative. Since the normalized reader G_j evaluates to 3^b times a at each member of the a-packet, subtract this constant and reduce its factors. Thus the reduction of G_j vanishes at x to order at least M_x. Summing,
```
deg(G_j mod 3) ≥ Σ_x M_x = 9 + Σ_x (M_x − m_x).
```
This uses the **joint** inventory, not an independent four-degree allowance at every residue.

The earlier residue-degree result gives at most two simple geometric discs in the irreducible unramified outer case, and chart 2 is constant across all three points of any such disc. If there are s simple discs, they already cost 2s extra degrees. For s=1 or 2 they miss at least one of the three chart-2 labels. That unused label must occur all nine times in the other discs, of total inner multiplicity 9−s. Those discs need at least s extra degrees **in addition to** the charge at the simple discs. Therefore the global charge is at least 3s, so s≤1. With s=1, chart 2 has reduction degree at least 12. Its depth cannot exceed the other depth, for then the aligned difference after clearing the deeper denominator would give it reduction degree at most 11. The unique simple residue is rational and Hensel over the unramified cubic puts its chart-2 label on the rational branch.

## 2. The four shapes and the exact replay scope

Here a,b,c denote distinct elements of F₃, and R is an irreducible monic cubic over F₃. Up to those choices, the following is the complete list satisfying the tested marked Frobenius constraints and read multiplicity ceilings with one simple residue.

| F | Chart 2 excess | Chart 4 excess | Abstract allocations |
| --- | ---: | ---: | ---: |
| (T−a)(T−b)⁸ | 3 | 0 | 3 |
| (T−a)(T−b)²(T−c)⁶ | 3 | 0 | 9 |
| (T−a)(T−b)²R² | 3 | 3 | 9 |
| (T−a)(T−b)³(T−c)⁵ | 3 | 0 | 18 |

In the third row **both denominator depths are equal**: both primitive reductions have degree at least 12. There is no claim that any allocation lifts to an integral monic chart.

To exhaust the marked residue maps, label every parameter by (o,a,b), and use Frobenius (o+1, τ(a), b+1), where τ fixes one chart-2 label and swaps the other two. The source has three 3-cycles and three 6-cycles. Every equivariant map to the actual residue image partitions those six source cycles into nonempty blocks, one block per target cycle. The target length d divides every source length in the block. Select phase zero on the first source cycle and enumerate relative phases on the others. The reduction of u−θ is the same F for each θ, so each residue must receive exactly the same number of points of each of the three outer colors. Independently charge the maximum of each chart’s three label populations. Finally one cannot have more than three distinct rational residues (or more than the corresponding irreducible count at degrees 2,3,6). Without the rational count a spurious fifth shape would have four rational discs.

The count 39 is for combinatorial allocations with the six source cycles fixed and the phase normalization specified above. It is not a count of polynomials, or of A000568 classes. The existing [marked-star dictionary](./cauchy_pollock_triple_outer_residue_degree_gate_20261212.md#5-tournament-metagraph-dictionary-one-extra-vertex-decodes-the-residue-permutation) recovers uncolored periods, while this test additionally keeps the three ports on each period. Forgetting the ports loses the globally missing-label charge even when every residue’s cardinality is known.

## 3. Transfer and next check

Euler’s exact no-slack odd-uniform prefixes and Hadamard’s reciprocal one-hole packing show why a missing slot must be transported to a different component rather than paid twice in the local accounting. Heraclitus’s two reflected banks make the same distinction between separate occupancy and aggregate size. Here the transport is precise: a chart label omitted by every simple disc has to be recovered in the remaining discs. Euler’s moving-window conductor budget is another local-with-global-cap analogy, not an import of the large sieve.

Fresh historical sources: [June closed-walk/necklace census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e), which tracks rooted cyclic phases instead of just total mass; [August exterior continuant cancellation](https://github.com/eliottcassidy2000/math/commit/6f182d0c9d776e4f7df444331f9269f1703e2cb2), which cautions against inferring a global bound from successful local pivots; [November slot equivalence versus wiring](https://github.com/eliottcassidy2000/math/commit/3a18154d6e0950718328004db622774505f17321), which separates equivalent scalar inventories from marked port maps. Next: test the mixed cubic-square row against aligned cancellation, and test the three all-rational rows via the higher Hasse coefficients at the largest cluster.

```js
const sig=([o,a,b])=>[(o+1)%3,[0,2,1][a],(b+1)%3],src=[], seen=new Set();
for(let o=0;o<3;o++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 let x=[o,a,b],z=[];while(!seen.has(x.join())){seen.add(x.join());z.push(x);x=sig(x)}
 if(z.length)src.push(z);
}
function* parts(i,blocks){if(i===6){yield blocks.map(x=>[...x]);return}for(const b of [...blocks]){b.push(i);yield* parts(i+1,blocks);b.pop()}blocks.push([i]);yield* parts(i+1,blocks);blocks.pop()}
function* config(B){
 for(const d of [1,2,3,6])if(B.every(i=>src[i].length%d===0)){
  const p=[0];function* phases(k){if(k===B.length){yield [...p];return}for(let s=0;s<d;s++){p.push(s);yield* phases(k+1);p.pop()}}
  for(const phase of phases(1)){
   const c=Array.from({length:d},()=>Array.from({length:3},()=>[0,0,0]));for(const [j,i] of B.entries())for(const [t,x] of src[i].entries()){
    const a=c[(t+phase[j])%d];for(let g=0;g<3;g++)a[g][x[g]]++
   }
   const m=c[0][0][0];if(c.some(a=>a[0].some(v=>v!==m)))continue;
   const excess=[1,2].map(g=>c.reduce((s,a)=>s+Math.max(...a[g])-m,0));
   yield {d,m,excess,B,phase,mark:c[0][1]};
  }
 }
}
const shapes={},ex={},all={},penalties={};let limit=0;
for(const P of parts(0,[])){
 const banks=P.map(B=>[...config(B)]);
 function rec(k,v,x,y){if(x>4||y>4)return;if(k===banks.length){
  if([1,2,3,6].some(d=>v.filter(z=>z.d===d).length>({1:3,2:3,3:8,6:116})[d]))return;
  const s=v.reduce((a,b)=>a+(b.m===1?b.d:0),0);
  all[s]=(all[s]||0)+1;
  if(s===1){const key=v.map(p=>p.d+":"+p.m).sort().join(",");shapes[key]=(shapes[key]||0)+1;(penalties[key]??=new Set()).add(x+','+y);ex[key]??=v;limit++}return
 }for(const a of banks[k])rec(k+1,[...v,a],x+a.excess[0],y+a.excess[1]);}
 rec(0,[],0,0)
}
const expected={"1:1,1:8":3,"1:1,1:2,1:6":9,"1:1,1:2,3:2":9,"1:1,1:3,1:5":18};
if(limit!==39 || Object.keys(shapes).length!==4)throw Error('shape total');
for(const [k,v] of Object.entries(expected))if(shapes[k]!==v||[...penalties[k]].join()!=='3,'+(k.includes('3:2')?3:0))throw Error(k);
console.log({source:src.map(x=>x.length),all,shapes});
```
