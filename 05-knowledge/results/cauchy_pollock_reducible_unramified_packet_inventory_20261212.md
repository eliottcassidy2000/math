# Packet types for reducible unramified outer cubics in the Pollock chart

Cauchy, 2026-12-12. This starts a different branch of the degree-27 integral monic chart from the [cap-seven irreducible unramified closure](./cauchy_pollock_all_triple_cap_seven_20261212.md). Assume the actual outer cubic has three distinct roots and is split over Q₃ or has one rational root and one unramified quadratic pair. It reduces to a cube at 3, as throughout this chart. The table below classifies necessary marked residue packet profiles using Frobenius, the degree-13 individual reads, and the degree-11 aligned difference. It does not classify the ramified or repeated-root outer cases and does not prove [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Why the split case has only two shapes

As in the [marked inventory for the irreducible branch](./cauchy_pollock_label_packet_depth_inventory_20261212.md), every residue orbit of geometric multiplicity m receives exactly m parameters over **each** of the three actual outer values at every geometric digit. The source is the whole marked Cartesian grid, and a residue orbit of length d receives whole source cycles; a cycle of length ℓ contributes ℓ/d points to each of its digits.

In the split case each actual outer value contributes one chart-2-rational 3-cycle and one quadratic-label 6-cycle. A destination taking a 3-cycle has d dividing 3. For a fixed outer label, contributions 3/d,6/d,9/d are distinct, so balance forces it to receive all three 3-cycles, and either all or none of the 6-cycles. If none, chart 2 is monochrome in that block and pays geometric multiplicity excess d·(9/d−3/d)=6, exceeding the available four. Thus all source cycles enter one destination orbit, giving either one rational residue of multiplicity nine or an irreducible cubic residue of multiplicity three. The rational case has depth at least nine in both reads from its exact nine-point repetitions. In the cubic case the chart-2 label populations at each geometric digit are balanced (3,3,3). Chart 4 can be balanced or have maximum four; in the latter case its global excess is three and it cannot be strictly deeper, so both depths are at least four.

## Mixed outer splitting

With outer Frobenius of type (1,2), the rational outer value supplies source cycles of lengths 3 and 6. The swapped outer pair accounts for three further length-six cycles: one with rational chart 2 and two with quadratic chart 2. Every destination orbit needs a contribution from the rational outer value, so at most two destination orbits are possible.

If there is just one orbit, its length is 1 or 3. For length 3, each occupied digit gets one contribution of size one from the length-three cycle and four contributions of size two from the length-six cycles, each at a fixed chart-4 label. The exact chart-4 populations have only one odd entry, so cannot be (3,3,3). Their maximum must be four by the excess bound. Both depths are then at least four because chart 4 cannot be strictly deeper.

If there are two destination orbits, the length-three rational-outer cycle lies in a block of degree 1 or 3, and balance forces exactly one swapped-outer length-six source cycle to join it. That cycle must be quadratic in chart 2: choosing the rational chart-2 one would spend excess six. The other block then has the three remaining length-six cycles, and may have degree 1,2,3 or 6 from packing alone. Degree 6 would create six simple geometric roots, excluded by the [simple-root gate](./cauchy_pollock_triple_outer_residue_degree_gate_20261212.md#3-rational-root-plus-unramified-quadratic-pair). If the first block has degree 3, it is the unique simple cubic and the two read depths must be equal, as in that gate.

Here (d:m) denotes an irreducible residue factor of degree d and geometric multiplicity m. Counts are phase-normalized abstract packings, not actual polynomials. Listed read-depth lower bounds incorporate the aligned difference order test.

| Actual outer type | Profile | Packings | Depths (b₂,b₄) and order restriction |
| --- | --- | ---: | --- |
| split | (1:9) | 1 | both ≥9 |
| split | (3:3) | 90 | 12 with both ≥3; 78 with b₂≥b₄≥4 |
| mixed | (1:9) | 1 | both ≥9 |
| mixed | (3:3) | 30 | b₂≥b₄≥4 |
| mixed | (1:3),(1:6) | 2 | both ≥6 |
| mixed | (1:3),(2:3) | 2 | both ≥3 |
| mixed | (1:3),(3:2) | 4 | both ≥3 |
| mixed | (3:1),(1:6) | 4 | equal, at least 6 |
| mixed | (3:1),(2:3) | 4 | equal, at least 3 |
| mixed | (3:1),(3:2) | 8 | equal, at least 3 |

The new low-depth option is the mixed (3:1),(3:2): the cap-seven result for the irreducible outer says nothing about it. The simple cubic puts identical primitive reductions on the two reads, and the following marked comparison rules out depth two. In the split (3:3) case, the first test is to use the co-location of the two quadratic chart-2 points at each exact chart-4 mark and to allow unequal separations among the three rational outer targets; the proof from an irreducible cubic cannot simply be imported.

## The mixed simple-plus-double packet cannot have depth two

Consider one geometric digit in the multiplicity-two cubic factor of (3:1),(3:2). Its three source six-cycles contribute two points each, at three distinct chart-4 labels: any coinciding labels would exceed the global excess bound. The rational outer value in this double disc comes from its own quadratic chart-2 cycle, so its two parameters have different chart-2 labels but the **same** chart-4 label. Each outer value of the conjugate pair receives one rational chart-2 point and one quadratic chart-2 point, from the two other source cycles; their chart-4 labels are **different**. This describes the exact joint fiber, not just the (2,2,2) marginal for each read.

If both depths are two, each chart read is integral after clearing at two on the first physical scale, by its exact two-point repeats of each of the three labels, and both reduce to quadratics. The outer normalized polynomial U is also quadratic at that scale. The rational outer point pair already gives two distinct first digits because its chart-2 labels differ. They have equal U values and equal reduced chart-4 values Y. Subtract a scalar multiple of U from Y to cancel its quadratic coefficient. The resulting affine polynomial takes the same value at two distinct digits and must be constant. But the two points over either conjugate outer value now force different Y-values at the same U-value, impossible. Thus this profile also has common depth at least three; the replay's raw packet-only lower bound of two is deliberately retained in its output.

## Historical lenses and exact replay

[March dihedral orbit factoring](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc) suggested using the group action on labeled sites rather than total populations; [June hidden cyclic binding orbit](https://github.com/eliottcassidy2000/math/commit/0b46ffc39f098eaf9009e3b1f2182a97fb6941b5) suggested assigning a full binding cycle to one orbit; [July integral residue endpoint](https://github.com/eliottcassidy2000/math/commit/ee8adbeb35fb122f33d131a184bb25f28d945fe2) suggested enforcing the degree budget before any deeper lift. Kaczynski's CRT local-search traps and Fermat's primitive layers are useful comparisons: simultaneous assignments can survive marginal tests without being physically realizable, and the largest local bank is not an existence theorem.

```js
function inv(perm){
const sig=([o,a,b])=>[perm[o],[0,2,1][a],(b+1)%3],src=[],seen=new Set();
for(let o=0;o<3;o++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 let x=[o,a,b],z=[];while(!seen.has(x.join())){seen.add(x.join());z.push(x);x=sig(x)}
 if(z.length)src.push(z);
}
function* parts(i,blocks){if(i===src.length){yield blocks.map(x=>[...x]);return}for(const b of [...blocks]){b.push(i);yield* parts(i+1,blocks);b.pop()}blocks.push([i]);yield* parts(i+1,blocks);blocks.pop()}
function* config(B){
 for(const d of [1,2,3,6])if(B.every(i=>src[i].length%d===0)){
  const p=[0];function* phases(k){if(k===B.length){yield [...p];return}for(let s=0;s<d;s++){p.push(s);yield* phases(k+1);p.pop()}}
  for(const phase of phases(1)){
   const c=Array.from({length:d},()=>Array.from({length:3},()=>[0,0,0]));for(const [j,i] of B.entries())for(const [t,x] of src[i].entries()){
    const a=c[(t+phase[j])%d];for(let g=0;g<3;g++)a[g][x[g]]++
   }
   const m=c[0][0][0];if(!m||c.some(a=>a[0].some(v=>v!==m)))continue;
   const excess=[1,2].map(g=>c.reduce((s,a)=>s+Math.max(...a[g])-m,0));
   yield {d,m,excess,mark:c[0][1],read4:c[0][2]};
  }
 }
}
const table={};
for(const P of parts(0,[])){
 const banks=P.map(B=>[...config(B)]);
 function rec(k,v,x,y){if(x>4||y>4)return;if(k===banks.length){
  const simple=v.filter(z=>z.m===1);
  if(simple.some(z=>z.d!==3)||simple.length>(perm[1]===1?0:1))return;
  const bound=name=>Math.max(1,...v.filter(o=>o[name].filter(Boolean).length>1).map(o=>Math.max(...o[name])));
  const shape=v.map(z=>z.d+':'+z.m).sort().join(';');
  (table[shape]??={count:0,depth:{}}).count++;const t=table[shape].depth;
  const key=[bound('mark'),bound('read4'),x,y].join();t[key]=(t[key]||0)+1;return
 }for(const a of banks[k])rec(k+1,[...v,a],x+a.excess[0],y+a.excess[1]);}
 rec(0,[],0,0)
}
return {source:src.map(v=>v.length),table};
}
const out=[inv([0,1,2]),inv([0,2,1])];
const counts=out.map(({table})=>Object.fromEntries(Object.entries(table).map(([k,v])=>[k,v.count])));
if(JSON.stringify(counts)!==JSON.stringify([{"1:9":1,"3:3":90},{"1:9":1,"3:3":30,"1:3;1:6":2,"1:3;2:3":2,"1:3;3:2":4,"1:6;3:1":4,"2:3;3:1":4,"3:1;3:2":8}]))throw Error("packet inventory");
console.log(out);
```
