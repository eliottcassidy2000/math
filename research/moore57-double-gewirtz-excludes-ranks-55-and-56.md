# Two Gewirtz ends rule out Moore edge-grid reshuffle ranks 55 and 56

**Conditional on two Gewirtz ends.** Neither the existence of a degree-57 Moore graph nor that of an unrestricted rank-55 palette is resolved. This closes both overlap candidates in the [rank-55 calculation](https://github.com/eliottcassidy2000/math/blob/590c2a8b04180c70dad0c2378219077e6d21dd06/research/moore57-rank55-double-gewirtz-two-overlaps_20261216.md) and also treats the [53 persistent colors at rank 56](https://github.com/eliottcassidy2000/math/blob/f55d2edd66e2330d431dff031505dbd1217846e1/research/moore57-edge-grid-low-reshuffle-rank-palette-rigidity_20261216.md). The key is to retain cycle lengths, not just displacements.

## A paired color cannot be low at both ends

Call a column matching P persistent if it appears exactly once in every row star. At row i let Q(i) be the unique row matched via P. This Q is a permutation: choose any column a, and view the matching from a to P(a), which gives Q on every i because each cell has a unique neighbor in any different column. Distinct persistent colors give different Q's, and their Q permutations all appear in every column star (each P is fixed-point-free). The entire move of one color is g:(i,a)→(Q(i),P(a)). All its successive pairs are graph edges. Thus g has no cycles of length three or four. If it has a two-cycle at even one cell, the reverse matching at that row pair must be both P and P⁻¹ (by uniqueness), so P=P⁻¹. Then Q=Q⁻¹. A single two-cycle therefore forces the whole color to be an involution on both ends.

Write u for the number of slots a Gewirtz automorphism sends to a marked neighbor. The [derangement census](https://github.com/eliottcassidy2000/math/blob/624d7074597ccb46e6021f56b8b7d49330ff2900/research/moore57-gewirtz-derangement-pencil-and-thirteen-overlaps.md) shows u is 8,14 or 20. Its refinement by cycle lengths gives:

- Every u=8 derangement has a 2- or 4-cycle, and none is an involution.
- Every u=20 derangement has a 2-cycle.

For a low-low pair choose one length in {2,4} at each end. The corresponding grid orbit of g has length lcm of those two lengths. Length four is forbidden; length two would force both factors to be involutions. This rules out every low-low color. The same logic rules out low-high and shows that any high-high color must consist of two involutions. In particular the earlier purported 3,440-overlap boundary would have ten involution colors and no others: the involution colors already have to be odd in number by inversion on the 55 palette labels.

## At most 40 persistent colors

Every full row or column star is a bank of 55 derangements that covers the ordered distinct slot pairs exactly once. It therefore has displacement sum 560, and if n14,n20 are its middle and high colors, n14+2n20=20. For any m persistent colors there are at least m−20 low colors at either end, since the persistent pairs embed in a full star at each end. Low-low is impossible, so 2(m−20)≤m, or **m≤40**. More precisely, if h_r,h_c are the numbers of high persistent colors at the two respective ends, every low color must pair with a middle color, giving

    m ≤ 40 − max(h_r + 2h_c, 2h_r + h_c).

At m=40 both ends have exactly twenty low and twenty middle persistent colors, paired crosswise. Every full star then has fifteen additional low colors. These inequalities do not assert feasibility at equality.

The archived reshuffle rigidity forces 55 persistent colors at rational rank 55 and 53 at rank 56, so both are impossible on a double-Gewirtz edge. Such an edge must have rational reshuffle rank at least **57**.

## Exact independent slot-cycle replay

Two generators are from the [pinned GAP PrimGrp (56,5) data](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). Their closure has 80,640 permutations. Generate the size-560 ordered-pair orbit to recover the valency-ten Gewirtz mark. The following complete scan checks both cycle claims.

```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");
let mark;
for(let b=1;b<n;b++){
  const orb=new Set(all.map(p=>n*p[0]+p[b]));
  if(orb.size===560){mark=orb;break;}
}
if(!mark) throw Error("missing mark");
const counts={8:0,14:0,20:0};
for(const p of all){
  if(p.some((x,i)=>x===i))continue;
  const u=p.filter((x,i)=>mark.has(n*i+x)).length;
  if(!(u in counts))throw Error("displacement");
  counts[u]++;
  const seen=Array(n).fill(false), lengths=[];
  for(let i=0;i<n;i++) if(!seen[i]){
    let j=i,k=0;
    do{seen[j]=true;j=p[j];k++;}while(j!==i);
    lengths.push(k);
  }
  if(u===8&&(!(lengths.includes(2)||lengths.includes(4))||lengths.every(k=>k===2)))throw Error("low type");
  if(u===20&&!lengths.includes(2))throw Error("high type");
}
if(counts[8]!==24360||counts[14]!==11520||counts[20]!==5040)throw Error("census");
console.log(counts);
```
