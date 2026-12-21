# Five punctures are optimal for six-vs-seven gauge type recovery

Use all [six-name cubic gauges](https://github.com/eliottcassidy2000/math/blob/9d963db6dae7bbc489de81b45f8f86857d25e5a8/research/lagrange-ten-slab-six-name-cubic-gauge-classification.md) versus the single [seven-name trade orbit](https://github.com/eliottcassidy2000/math/blob/05f379c39d52f3c03b850ef7134b8d886143ef7b/research/erdos-seven-name-cubic-gauge-disjoint-trade.md), with unknown sign in both classes. Read the 252 named five-set signs without repetition. Type recovery, unlike recovering the precise word, needs only between-type distance. At required distance 30 (e.g. 14 wrong replies and one erasure), exactly **247** fixed reads suffice. At distances 31 and 32 the exact budgets are 251 and 252.

The [distance replay](https://github.com/eliottcassidy2000/math/blob/fad41b00d6171a9efac935f442bca2dc5ef217ab/research/erdos-six-seven-name-gauge-code-distance.md) finds two closest six-name words to the seven-name reference, both on support (0,2,3,4,5,6), and the next full named distance is at least 40: inspect paired distances 17,18,19, all zero. The two distance-32 disagreements contain every two-site intersection type. Their three-site orbit types comprise all but these four:
```
sorted pair intersections   common intersection
333                         1 or 3
223                         0 or 2
```
The invariant describes the entire eight-cell Venn diagram up to reordering the three sites. By coordinate permutation these two disagreements suffice to test whether any triple of omitted sites is forbidden. The short replay below computes this table.

For distance 30, on any compatible omission set every triple has either all intersections 3 and common intersection 2, or intersections (2,2,3) and common intersection 1. Edges of intersection 2 therefore form a cut (each triangle has even cut parity). Complement the sites on one side, preserving compatibility because every disagreement is closed under complement. Now every pair intersects in 3, and every triple intersects in 2: complementing the exceptional vertex of a (2,2,3) triple gives common intersection 3−1=2. Fix a base five-set. The other sites remove a pair from it and add a pair from its complement. Triple intersections with the base force the removed pairs to be distinct and pairwise intersecting; pair intersections of sites then force the same property for the added pairs. A pairwise-intersecting family of distinct pairs on five names is either a star or a triangle, and has size at most four. Thus at most five sites can be omitted.

Five are attained: take the base {0,1,2,3,4}, and for i=1,2,3,4 replace the pair {0,i} by {5,5+i}. These five sites have every pair intersection 3 and every triple intersection 2. No distance-32 disagreement includes three of them, and distances ≥40 lose at most five, so the bank works. One omission always works at distance 31, but any two sites appear in some distance-32 disagreement by transitivity on each pair type. At distance 32 even one omission is forbidden by transitivity on sites.

Replay below uses the functions Q, read, pop, seq from the linked distance replay. Its added ascertainment for the next distance is `if(s.hist.slice(17,20).some(Boolean))throw Error("gap")`.

```js
const sites=seq(1024).filter(x=>pop(x)===5), I=[0,2,3,4,5,6];
const G=new Set([33,34,10,12,20,17]);
const Hs=[[48,24,12,6,34],[48,20,12,10,34]].map(H=>new Set(H));
const all=new Set(),pairs=new Set(),hits=new Set();
const type=(x,y,z)=>[pop(x&y),pop(x&z),pop(y&z)].sort().join("")+":"+pop(x&y&z);
function add(S,acc,pp){
 for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
  if(pp)pp.add(pop(S[i]&S[j]));
  for(let k=j+1;k<S.length;k++)acc.add(type(S[i],S[j],S[k]));
 }
}
add(sites,all);
for(const H of Hs){
 const D=sites.filter(x=>Q(x)!==read(I.reduce((a,b,i)=>a|((x>>b&1)<<i),0),G,H));
 if(D.length!==32)throw Error("cross distance");
 add(D,hits,pairs);
}
if(all.size!==28||pairs.size!==5||
   [...all].filter(t=>!hits.has(t)).sort().join()!=="223:0,223:2,333:1,333:3")
 throw Error("cross disagreement orbits");
```

For **full** recovery of the combined family, Gauss's six-name budgets 245, 251, 252 at distances 22, 23, 24 are unchanged: the old witnesses omit at most seven sites, so the new within-orbit and between-type distances at least 32 remain adequate. Neither result asserts an optimum after including other seven-name or larger-support gauges.
