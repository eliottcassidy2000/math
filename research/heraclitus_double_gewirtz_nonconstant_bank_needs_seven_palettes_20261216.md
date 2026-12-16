# Nonconstant double-Gewirtz banks need at least seven different palettes

On a double-Gewirtz edge of a hypothetical degree-57 Moore graph, suppose a sector of the off-diagonal column-pair support is a permanent bank: it is partitioned by strip permutations in each row, with the same support in every row. A **palette class** is the set of rows using one particular partition of that bank. If the bank is nonconstant, it must use **at least seven palettes**. Moreover a class of size 14 forces **at least eight palettes**. This tests candidates including the surviving rank-73 regime, but does not prove that rank 73 forces fewer palettes.

## Agreement sets are unions of palette classes

This extends the [two-palette fixed-slot argument](https://github.com/eliottcassidy2000/math/blob/91062b14fabe87f9a8d6d1836d48dae733778de6/research/moore57-two-palette-small-bank-rules-out-rank-72.md). For two different bank positions (a,b),(c,d), consider their two transposed matchings Q_ab,Q_cd on rows. In any row the two positions are in the same palette strip iff Q_ab and Q_cd agree there. Thus their agreement set is a union of whole palette classes. If they agree somewhere and not everywhere, the two automorphisms differ, and the agreement set is a fixed set of a nonidentity automorphism of the row-side Gewirtz mark.

Every class C of a nonconstant bank has such a witness W_C containing it. Pick a different palette; because the two partitions of the same support have the same number and sizes of blocks, some pair of positions in a strip of C is separated in that other palette. Its transposed agreement is proper and contains C. In the full [56-slot Gewirtz action](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165), the proper fixed-set sizes are 0,1,2,4,6,8,14. Therefore every class has size at most 14, and every class with at least nine rows has a 14-set witness. Distinct classes of size at least nine cannot share one witness, and such a witness can contain no second large class.

The 120 distinct 14-sets form one orbit. The maximum sizes of a union of 1,2,3,4 of them are **14,26,38,47** by the exact check below. In particular any two meet. We also use the [separate checked fact](https://github.com/eliottcassidy2000/math/blob/1ab27ad6257b5d5b0d35e33307d30aca6fc06865/research/moore57-gewirtz-no-eight-nine-palette-rank-at-least-73.md) that no 14-fixed set is disjoint from an 8-fixed set.

## No bank can use two through six palettes

Suppose there are k≤6 nonempty palette classes; let l count the classes of size at least nine.

- If l=0 or 1 there are at most 48 or 14+5·8=54 rows.
- For l=2,3,4, the union of the l witnesses contains every large class and at least one entire small class: a pair of witnesses meet, and the intersection, being a union of classes, cannot contain a large class. If all classes are large the intersection is already impossible. Otherwise the total number of rows is at most U_l+8(k−l−1); at k=6 these bounds are 50,54,55 respectively.
- If l=5 there must be a small class, hence k=6. Every pair of witnesses meets in that same sole small class, of size s. Each large class must then have size 14−s, so the total is 70−4s, which cannot equal 56.
- If l=6 there is no small class to mediate an intersection between two witnesses.

If one class has size 14, its witness equals that class. The witness for every other class is disjoint from it: their union would exceed 14. Such a disjoint witness has size at most six by the separate 14-versus-8 disjointness veto and the possible fixed sizes. Covering the other 42 rows needs at least seven more classes. This proves the additional eight-palette condition.

The argument uses named agreement sets and is independent of coefficient field. It requires a fixed-support permanent bank; with a row-dependent support, an agreement set need not be a union of the corresponding bank classes.

## Exact union replay

The two generators and the 56-slot action below are the pinned ones already used in the marked Gewirtz integer replay. The orbit check allows the first 14-set to be fixed for the union search. The maximum 47 for four sets, not merely their non-disjointness, is needed in the l=4 case.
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


const M=new Set;function hw32(x){x>>>=0;x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
for(const p of all){let x=0n,k=0;for(let i=0;i<56;i++)if(p[i]===i){k++;x|=1n<<BigInt(i);}if(k===14)M.add(x);}
const a=[...M],test=[a[0]],orbit07=new Set(test);for(let i=0;i<test.length;i++)for(const g of gens){let v=0n;for(let j=0;j<56;j++)if(test[i]>>BigInt(j)&1n)v|=1n<<BigInt(g[j]);if(!orbit07.has(v)){orbit07.add(v);test.push(v);}}
const L=a.map(v=>Number(v&0xffffffffn)>>>0),R=a.map(v=>Number(v>>32n)), max=[];let best=[];
for(let n=1;n<=4;n++){let hi=0;function dfs(k,start,x,y,id){if(k===0){const c=hw32(x)+hw32(y);if(c>hi){hi=c;best=id.slice();}return;}for(let i=start;i<=a.length-k;i++){id.push(i);dfs(k-1,i+1,x|L[i],y|R[i],id);id.pop();}}
dfs(n-1,1,L[0],R[0],[0]);max.push([hi,best]);if(hi===56)break;}
if(orbit07.size!==120||max.map(x=>x[0]).join()!=="14,26,38,47")throw Error("fixed-set union census");

```
