# Gewirtz matching palettes need seven strips to mix: rank at least 72

**A one-ended palette lemma, and a two-ended Moore obstruction.** Use the named 56-slot Gewirtz group. Any two distinct automorphisms agree at at most 14 slots; the next possible agreement count is 8. More strongly, the fourteen-slot fixed sets of the 120 elements with that many fixed points intersect pairwise (7,140 distinct pairs, checked below).

Compare two palettes of disjoint automorphism graphs. A strip P absent from the second palette meets at least seven of its strips. To see this, normalize P to the identity. Its intersections with the second palette partition the 56 addresses into fixed sets of distinct nonidentity automorphisms. At most one has size 14, since the large fixed sets intersect. Six parts therefore cover at most 14+5·8=54 addresses. The bound does not just prohibit two-strip swaps: a proposed changed strip intersecting fewer than seven original colors is impossible. If a strip meets exactly seven and none of the intersections has size fourteen, all seven intersections must have size eight.

Apply this to the first-split partition argument in the [rank-63 proof](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md). In a bipartite overlap component with a newly split initial strips and b new strips, the rank increment is at least b−1 over any field. Those a initial strips have size 56 and are disjoint, so b≥a. Now b≥7 too: all neighbors of any one selected strip occur in its component. Hence b−1 ≥ 6a/7 for every a≥1. Summing yields
```
r ≥ 55 + ceil(6(55−m)/7).
```
This needs a Gewirtz mark on the palette side but does not need the other end to be Gewirtz. If both ends are Gewirtz, [the persistent-color ceiling](https://github.com/eliottcassidy2000/math/blob/b1fb9ed0da3d8f3aa033c14a48fd8bcf3955bffe/research/moore57-double-gewirtz-rank-at-least-65-saturating-mark-budgets.md) gives m≤36, so **r≥72 over every field**. If r=72, then m≥36, so exactly 36 persist and the earlier trace still forces overlap 2,900. Rank 72 is not claimed attained. This compares actual combined palettes even when no low-rank normal form is assumed.

## Complete group replay (JavaScript)

Generators from the [pinned GAP primitive group (56,5)](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). The ordered orbital of size 560 is the Gewirtz adjacency, as in the earlier displacement census.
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
const hist={}, largest=[];
for (const p of all) {
  let bits=0n,k=0;
  for(let i=0;i<n;i++) if(p[i]===i){bits|=1n<<BigInt(i);k++;}
  hist[k]=(hist[k]||0)+1;
  if(k===14)largest.push(bits);
}
if(JSON.stringify(hist)!==JSON.stringify({0:40920,1:16128,2:16520,4:6300,6:336,8:315,14:120,56:1}))throw Error(JSON.stringify(hist));
if(new Set(largest).size!==120)throw Error("marked sets");
for(let i=0;i<largest.length;i++)for(let j=0;j<i;j++)if(!(largest[i]&largest[j]))throw Error("disjoint large fixed sets");
```
