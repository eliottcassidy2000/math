# At most four repetitions per nonpersistent Gewirtz strip, and rational rank at least 99

**Conditional on both Gewirtz marks.** This is a rational (also real) reshuffle-rank bound. It does not claim rank 99 over finite fields or decide the degree-57 existence question. It uses the [36-persistent-color bound](https://github.com/eliottcassidy2000/math/blob/57b0fc937f2fa1e63d0d68e87205bf48c355acc1/research/moore57-double-gewirtz-persistent-colors-at-most-36.md), the [finite Gewirtz fixed-point census](https://github.com/eliottcassidy2000/math/blob/1ab27ad6257b5d5b0d35e33307d30aca6fc06865/research/moore57-gewirtz-no-eight-nine-palette-rank-at-least-73.md) and the [two-palette agreement test](https://github.com/eliottcassidy2000/math/blob/91062b14fabe87f9a8d6d1836d48dae733778de6/research/moore57-two-palette-small-bank-rules-out-rank-72.md).

For the full 56-slot Gewirtz group, the largest numbers of common pointwise fixers (counting identity) of named sets of size 4, 5, and 7 are respectively 16, 4, 2. Every nonidentity group element fixes at most 14 slots. The attached scan recalculates these numbers directly from the pinned primary generators; smaller allowed holonomy groups inherit the upper bounds.

## Repeat the argument on both axes

Fix a nonpersistent column strip P, and let I be the set of grid rows whose stars use it. Every ordered column pair x in the support of P determines a row permutation Qₓ by transposing the grid chart. All these Qₓ agree on every i in I, with Qₓ(i) equal to the row joined by P from i.

There are at least four distinct Qₓ. In fact choose one row star not using P. Its permutations each meet at most 14 of the 56 positions in P, by the fixed-point bound. So at least four strips from that star meet P, and their corresponding Qₓ take different values at the chosen row. Upon normalizing one Qₓ to identity, the four distinct maps are in the pointwise stabilizer of I. Since seven slots admit at most two pointwise fixers, |I|≤6. This holds equally after exchanging axes.

Next, every Qₓ here is itself nonpersistent. A persistent row permutation Q has a paired persistent column permutation P': at every column a take the unique P'(a) for which the transpose strip is Q. This gives a permutation by the column and row matching rules. If one x in the support of P had persistent Qₓ, then P and P' would overlap. They coexist in any row star that uses P, where different strips are disjoint. Hence P=P', contrary to nonpersistence. As each nonpersistent Q repeats at most six times on the whole transpose axis, the 56 positions of P now give at least ten distinct Qₓ. A five-slot stabilizer has size at most four. Therefore **|I|≤4**. At the three- or four-repeat boundary the corresponding named stabilizer has size at least 14. In particular any nonconstant axis requires at least fourteen distinct full palettes, since each contains some nonpersistent strip and each such strip occurs in at most four stars.

## The real Gram inequality

Remove the m persistent blocks; these are isolated 56-by-56 all-ones blocks, one for each paired persistent color. The residual reshuffle E has n=56(55−m) rows and columns, with 56 ones on each row and column. Each row of E is still a full matching strip. Let G=EEᵀ. Then G has diagonal 56, row sum 3136, and entries equal to 56 only on repeats, at most four per row counting itself. Every other entry is at most 14. Consequently each row has squared norm at most

    4·56² + 14(3136−4·56) = 17·56².

Cauchy–Schwarz on the nonnegative eigenvalues gives rank(E)≥(tr G)²/tr(G²)≥n/17. Adding back the persistent blocks gives

    rank(D) ≥ m + ceil(56(55−m)/17).

This decreases with m, so m≤36 gives **rank(D)≥99**. If m≤35 the bound is already 101, so ranks 99 or 100 would force m=36 and hence undirected overlap 2,900. These are necessary conditions, not attainable examples.

## Exact stabilizer replay (JavaScript)

The source is the [pinned GAP PrimGrp (56,5) entry](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). Count the nonidentity elements containing each named subset in their fixed slots, then add identity. Missing subsets have only identity.

```js
const generators=["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const id=Array.from({length:56},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[],seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++)for(const g of gens)add(all[i].map(v=>g[v]));
if(all.length!==80640)throw Error("group size");
const fixed=all.slice(1).map(p=>p.flatMap((v,i)=>v===i?[i]:[]));
if(Math.max(...fixed.map(S=>S.length))!==14)throw Error("fixed point bound");
for(const [size,want] of [[4,16],[5,4],[7,2]]){
  const counts=new Map();
  let max=1;
  for(const S of fixed)if(S.length>=size){
    function subsets(i,k,key){
      if(!k){
        const v=(counts.get(key)??1)+1;
        counts.set(key,v);max=Math.max(max,v);return;
      }
      for(;i<=S.length-k;i++)subsets(i+1,k-1,key*56+S[i]);
    }
    subsets(0,size,0);
  }
  if(max!==want)throw Error("stabilizer "+size);
  console.log(size,max);
}
```
