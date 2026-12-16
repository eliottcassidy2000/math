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

## Sharper exact cover and the rank-72 boundary

In fact a changed strip meets **at least eight** strips. A seven-part fixed-set partition must have either a fourteen-slot set, or seven eight-slot sets. The action on the eight-slot sets and on the fourteen-slot sets is transitive separately, as checked by the replay below. Fix one representative of the relevant size and use exact-cover search on its complement. Neither case closes. The rank bound strengthens to r ≥ 55+ceil(7(55−m)/8), still 72 at m=36.

At rank 72 the first-split decomposition has just two components in the entire chronological count, each with b=a. Indeed total rank increment is 17 and 19 strips must first split. Each overlap component uses at least 7a/8, and the total scaled slack is only 8·17−7·19=3. For any a≤7, b≥8 gives slack at least 7. For a≥8, b>a gives slack at least 8. Hence all components have a=b≥8. There must be exactly two: one component at a=b=19 would already cost 18, and three cannot fit. The two sizes are **8+11 or 9+10**. In each component, the b new strips exactly fill the a old strips by counting their equal sizes. Thus the two groups that *first* split are exactly conserved as sets at their introduction. This does not assert that every subsequent palette is confined to those two banks.

Append this exact test to the group replay. A cover of eight fixed sets does exist without requiring the corresponding automorphisms to be pairwise pointwise disjoint; it is not asserted realizable by a palette.

```js
const F={};
const U=(1n<<56n)-1n, B=Array.from({length:56},(_,i)=>1n<<BigInt(i));
for(const p of all){
  let z=0n,c=0;
  for(let i=0;i<n;i++)if(p[i]===i){z|=B[i];c++;}
  if(c&&c<n)(F[c]??=new Set).add(z);
}
const moved=(mask,p)=>B.reduce((s,x,i)=>mask&x?s|B[p[i]]:s,0n);
function orbit(S){
  const f=[...S][0],L=[f],D=new Set(L);
  for(let i=0;i<L.length;i++)for(const g of gens){
    const t=moved(L[i],g);
    if(!D.has(t)){D.add(t);L.push(t);}
  }
  if(D.size!==S.size || L.some(t=>!S.has(t)))throw Error("orbit");
  return f;
}
for(const z of [8,14]){
  const head=orbit(F[z]);
  const sizes=z===8?[8]:[8,6,4,2,1];
  const masks=sizes.flatMap(k=>[...F[k]].filter(u=>!(u&head)).map(u=>[u,k]));
  const bank=B.map(b=>masks.filter(([u])=>u&b));
  let nodes=0;
  function cover(todo,d,sz){
    nodes++;
    if(!todo)return true;
    if(!d||sz>8*d)return false;
    let best=null;
    for(let i=0;i<56;i++)if(todo&B[i]){
      const e=bank[i].filter(([u,k])=>(u&todo)===u&&sz-k<=8*(d-1));
      if(!best||e.length<best.length)best=e;
      if(!best.length)return false;
    }
    return best.some(([u,k])=>cover(todo^u,d-1,sz-k));
  }
  if(cover(U^head,6,56-z)||nodes!==(z===8?76:1790))throw Error([z,nodes]);
}
```

## The two banks at rank 72 really are permanent, in every characteristic

In the preceding first-split argument each equal-size overlap component spends its entire dimension surplus locally. The final row span is therefore the direct sum of the persistent indicators and the two independent bank spans. Each bank span is generated by its two partitions: the original parts and the new parts at the first-split event. Call the smaller bank size k, so k is 8 or 9.

Let W be any actual matching strip. If it equals one of the small bank's generator strips, it already lies entirely in that bank. Otherwise it agrees with each generator strip in at most 14 slots, leaving at least 42 slots where the restriction of W has value zero. Represent the restriction by coefficients u_i+v_j on intersections of the two partitions of the bank. The zero intersections form a bipartite graph on k+k parts. Each vertex is incident to at least five such intersections. Indeed a generator strip is compared with a disjoint palette; at most one of its intersections has size fourteen, the others at most eight, so four would account for at most 38 of the 42 required zero slots.

A bipartite graph on k+k vertices of minimum degree five is connected when k≤9: each component would otherwise use at least five vertices on each side. Thus the equalities u_i+v_j=0 along the zero graph force all u_i equal and all v_j their negatives, over every field. The entire restriction is zero. Therefore each actual matching strip either lies in the small bank or avoids it. It also cannot partly meet a persistent block, on which every span vector is constant; a whole persistent block already exhausts its 56 slots. This proves that all palettes respect the **same two nonpersistent banks, of sizes 8+11 or 9+10**. The argument holds separately for the transposed reshuffle. This upgrades the chronological classification above to a global invariant partition, without using a characteristic restriction.
