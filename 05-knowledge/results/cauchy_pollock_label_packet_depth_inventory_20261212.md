# Exact packet depths in all irreducible unramified triple-outer Pollock shapes

Cauchy, 2026-12-12. This continues the integral monic triple-outer degree-27 clock under the additional hypothesis that the actual outer cubic is irreducible unramified over Q₃. The two marked shift polynomials have degree at most 13 and aligned difference degree at most 11. The new inventory covers **all-multiple inner residues as well as the last simple residue**. In every surviving allocation **both** read depths are at least three; many shapes force depth six or nine in at least one read. This is a finite sieve for the clock, not a pointwise result on tetrahedral representations.

## Exact packet inequality, credited to Parmenides

[Parmenides noticed](https://app.slack.com/archives/C0CR5PHT4LR/p1797035795724649) that the shallow affine read on a thick rational disc cannot have exact repeats. His stronger formulation is the one used here. At a disc with unramified parameter roots, choose an unramified integral lift a of its residue. Suppose a read G/3^b takes at least two actual labels there, with distinct residues. Put T=a+3Z and let w be the minimum valuation of the nonconstant coefficients of G(a+3Z). Evaluation at two different labels shows w≤b. At a fixed label attained M times, subtract its exact scaled value and divide by 3^w. All coefficients of the resulting polynomial are integral (for the constant, evaluate any one of its roots). Monic division by its M integral linear factors survives reduction, while the reduced degree is at most w, from the factor 3^k in the coefficient at order k. Thus **b≥w≥M**. The proof works also for a lift a in an unramified extension, not just a rational lift; integer valuations and an integral first digit are the hypotheses that matter.

The largest packet is taken only in discs where the chosen read takes at least two labels. A monochrome disc still contributes multiplicity to the primitive degree budget but does not by itself force this denominator inequality. The all-depth primitive bound uses e_j=Σ_x(max label count−m_x), exactly as in the [marked label-conservation result](./cauchy_pollock_last_simple_disc_label_budget_20261212.md). Necessarily deg(G_j mod 3)≥9+e_j. Thus e_j=3 or 4 prevents that read from being the strictly deeper one: scaling the aligned difference to its depth would cap the reduction at degree 11.

## Full table

Write (d:m) for one irreducible residue factor of degree d and multiplicity m. A repeated block in the first column means distinct irreducible factors. The lower bounds incorporate b₄≥b₂ when the chart-2 excess forces it, and the analogous converse. Counts are normalized abstract marked allocations, not polynomials.

| Residue factors | Allocations | Lower bounds (b₂,b₄) | Depth order |
| --- | ---: | --- | --- |
| 1:9 | 1 | (9,9) | not forced by this test |
| 3:3 | 3 | (3,3) | not forced |
| 1:2, 1:7 | 3 | (9,9) | b₂≤b₄ |
| 1:3, 1:6 | 9 | (6,6) | not forced |
| 1:3, 3:2 | 9 | (3,3) | b₄≤b₂ |
| 1:4, 1:5 | 9 | (6,6) | b₂≤b₄ |
| 1:2, 1:3, 1:4 | 18 | (6,6) | b₂≤b₄ |
| 1:3, 1:3, 1:3 | 6 | (3,3) | not forced |
| **1:1**, 1:8 | 3 | (9,9) | b₂≤b₄ |
| **1:1**, 1:2, 1:6 | 9 | (6,6) | b₂≤b₄ |
| **1:1**, 1:2, 3:2 | 9 | (3,3) | b₂=b₄ |
| **1:1**, 1:3, 1:5 | 18 | (6,6) | b₂≤b₄ |

Thus the entire one-simple shallow-two lane is closed, superseding the conditional [depth calculations](./cauchy_pollock_last_simple_disc_asymmetric_depth_five_20261212.md), [reflection endpoints](./cauchy_pollock_shallow_two_equality_reflection_20261212.md), and [square-class endpoints](./cauchy_pollock_depth7_norm_and_depth8_scalar_20261212.md). Those conditional calculations can be repurposed as interpolation tests; their hypothetical depth-two inputs are not live candidates. The new all-multiple counts are the 58 rows above the bold simple entries, not independent coordinates selected freely. The finite replay starts from the Galois equivariant 27-point grid, partitions the six source cycles, and exhausts possible target cycle lengths and relative phases. It enforces the same outer multiplicity in each residue, all available residue factors over F₃, and both exact chart-label excesses before extracting packet depths.

## Useful connection and next step

The table is a companion to [the marked tournament star decoder](./cauchy_pollock_triple_outer_residue_degree_gate_20261212.md#5-tournament-metagraph-dictionary-one-extra-vertex-decodes-the-residue-permutation): cycle lengths alone give the allowed target sizes, while a marked port histogram detects multiplicities and signed constraints invisible after taking the ordinary tournament quotient. Hardy's prime-field rank splits among Laplacian twins are a useful warning not to identify these two kinds of read. The immediately approachable arithmetic target is the (3,3) all-multiple lane, especially the single degree-three residue factor of multiplicity three, along with the sole one-simple cubic-square shape. The rational, quadratic and ramified outer splitting cases without simple residues are not classified by this table. [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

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
   yield {d,m,excess,B,phase,mark:c[0][1],read4:c[0][2]};
  }
 }
}
const shapes={},ex={},all={},penalties={},zero={},one={};let limit=0;
for(const P of parts(0,[])){
 const banks=P.map(B=>[...config(B)]);
 function rec(k,v,x,y){if(x>4||y>4)return;if(k===banks.length){
  if([1,2,3,6].some(d=>v.filter(z=>z.d===d).length>({1:3,2:3,3:8,6:116})[d]))return;
  const s=v.reduce((a,b)=>a+(b.m===1?b.d:0),0);
  all[s]=(all[s]||0)+1; const bound=name=>Math.max(1,...v.filter(o=>o[name].filter(Boolean).length>1).map(o=>Math.max(...o[name]))); const shape=v.map(z=>z.d+':'+z.m).sort().join(';');const key2=[shape,bound('mark'),bound('read4'),x,y].join('|');const t=s?one:zero;t[key2]=(t[key2]||0)+1;
  if(s===1){const key=v.map(p=>p.d+":"+p.m).sort().join(",");shapes[key]=(shapes[key]||0)+1;(penalties[key]??=new Set()).add(x+','+y);ex[key]??=v;limit++}return
 }for(const a of banks[k])rec(k+1,[...v,a],x+a.excess[0],y+a.excess[1]);}
 rec(0,[],0,0)
}
const expectedZero={"1:9|9|9|0|0":1,"3:3|3|3|0|0":3,"1:2;1:7|9|7|3|0":3,"1:3;1:6|6|6|0|0":9,"1:3;3:2|3|3|0|3":9,"1:4;1:5|6|5|3|0":9,"1:2;1:3;1:4|6|4|3|0":18,"1:3;1:3;1:3|3|3|0|0":6}, expectedOne={"1:1;1:8|9|8|3|0":3,"1:1;1:2;1:6|6|6|3|0":9,"1:1;1:2;3:2|3|3|3|3":9,"1:1;1:3;1:5|6|5|3|0":18};
function verify(got,exp){if(Object.keys(got).length!==Object.keys(exp).length)throw Error('length');for(const [k,v] of Object.entries(exp))if(got[k]!==v)throw Error(k);}
verify(zero,expectedZero);verify(one,expectedOne);
console.log({zero,one});
```
