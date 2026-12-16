# Double-Gewirtz strips repeat at most twice, and rational reshuffle rank is at least 134

**Conditional on both Gewirtz marks.** This strengthens [Hardy's rational rank-99 result](https://github.com/eliottcassidy2000/math/blob/6d49ecdd4645eac102a4ece9e869c3164ec2668e/research/moore57-double-gewirtz-strip-stabilizers-rational-rank-99.md). It concerns rational and real rank, not the rank in small characteristic or unrestricted Moore-57 existence.

## Inspect the stabilizer's slots, not just its order

For a nonpersistent strip P let I be the named rows whose stars use it. The 56 positions of P give opposite-axis (transpose) strips Q_x, all nonpersistent by Hardy's argument. They agree on I, so normalizing one Q_x makes them a subset of the pointwise stabilizer G_I. Hardy proves that any nonpersistent strip repeats at most four times; therefore there are at least 14 distinct Q_x. In a row j outside I, the number of distinct values Q_x(j) is exactly the number of strips of that row star which meet P. By the [eight-strip lemma](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md) this is at least eight. Consequently every orbit of G_I outside I has size at least eight. In particular G_I cannot fix an extra named row.

Here is the full stabilizer-orbit census for the small named sets that can have at least 14 pointwise fixers. It uses the pinned GAP model, and no choice of holonomy subgroup can expand an orbit.

| size of I | order | orbit lengths | number of sets |
|--:|--:|---|--:|
| 2 | 32 | 1,1,2,4,8,8,16,16 | 1260 |
| 2 | 144 | 1,1,9,9,36 | 280 |
| 3 | 16 | 1,1,1,1,4,8,8,8,8,16 | 2520 |
| 4 | 16 | 1,1,1,1,4,8,8,8,8,16 | 630 |

This rules out three and four repeats and leaves only the order-144 type for two repeats. Its 280 pairs are exactly the edges of the Gewirtz mark: the disjoint off-diagonal orbitals of the action have sizes 560 and 2520 on ordered pairs, so the pointwise stabilizer orders are respectively 80640/560=144 and 80640/2520=32. The same conclusion holds on the other axis.

## Refine the Gram bound by keeping the row stars

Remove the m persistent blocks and let E be the remaining square reshuffle of order n=56(55−m), with each row of weight 56. For a fixed nonpersistent strip P, its squared intersections with all strips in one row star sum to 56² if it appears in that star. There are at most two such stars. In a star not containing P, the intersection sizes sum to 56. Each is at most eight except for at most one size 14: after P is normalized to the identity, these are disjoint fixed sets, and any two fixed sets of size 14 intersect, by the cited group census. If there is no 14 the squared sum is at most 448. Otherwise the remaining mass is 42 and, even allowing arbitrary nonnegative integers bounded by eight, its squared sum is at most 5·8²+2². Thus each such star contributes at most 520, including the 14². Persistent strips have zero intersection with P and need not be included.

The Gram matrix EEᵀ therefore has row squared norm at most 2·56²+54·520=34,352. Its trace is 56n. The real trace-rank bound gives
```
rank(reshuffle) ≥ m + ceil(56(55−m)·56² / 34352).
```
Using m≤36 yields **134**. No 134-rank completion is constructed.

## Exact replay

The census uses Hardy's two pinned GAP generators and the same degree-56 action. A common stabilizer orbit is computed from the images under every element fixing I, not from an unlabeled fixed-point histogram.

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

function stabilize(k){
 const by=new Map();
 for(const P of all.slice(1)){
  const S=P.flatMap((x,i)=>x===i?[i]:[]);
  const rec=(j,a)=>{if(a.length===k){const key=a.join();if(!by.has(key))by.set(key,[]);by.get(key).push(P);return;}for(;j<=S.length-(k-a.length);j++)rec(j+1,[...a,S[j]]);};
  if(S.length>=k)rec(0,[]);
 }
 const out={};
 for(const [I,list] of by){
   const sz=list.length+1;if(sz<14)continue;
   const unseen=new Set(id);const sizes=[];
   for(const i of id)if(unseen.has(i)){
     const orbit=new Set([i,...list.map(P=>P[i])]);for(const j of orbit)unseen.delete(j);sizes.push(orbit.size);
   }
   const key=sz+":"+sizes.sort((a,b)=>a-b).join(".");
   out[key]=(out[key]??0)+1;
 }
 return out;
}
const expect=[
 {"32:1.1.2.4.8.8.16.16":1260,"144:1.1.9.9.36":280},
 {"16:1.1.1.1.4.8.8.8.8.16":2520},
 {"16:1.1.1.1.4.8.8.8.8.16":630}
];
for(let k=2;k<=4;k++){
 const E=expect[k-2],V=stabilize(k);
 if(Object.keys(E).length!==Object.keys(V).length||Object.keys(E).some(x=>E[x]!==V[x]))throw Error(k);
}
let lower=Infinity;
for(let m=0;m<=36;m++)lower=Math.min(lower,m+Math.ceil(56*(55-m)*56**2/(2*56**2+54*520)));
if(lower!==134)throw Error("Gram bound");

```
