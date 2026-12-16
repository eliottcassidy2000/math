# Ordinary Latin counts: the exact distance tariff, even without repeated positions

Take the full named six-bit Latin chart, with two bits in each of three bundles. A query is a sum of two chosen literals from distinct bundles, with outside contributions known. The result concerns wrong **reports**, not physical Moore graph edits. We extend and correct [Hadamard's first distance-three result](https://github.com/eliottcassidy2000/math/blob/aaefac28e740bbeebb1937a7fdd863a9a0be1da7/research/moore57-latin-ordinary-count-one-error-exact-ten.md) and distinguish the [larger carry-only tariff](https://github.com/eliottcassidy2000/math/blob/3930e3dceff9b2aa57b0d28cd31ce70f02a99c12/research/moore57-latin-carry-one-fault-sharp-eighteen.md).

The exact fixed ordinary-count budget at distance d is
```
d:        1   2   3   every d≥4
queries:  6   7   9   3d
```
with repetitions allowed. With **distinct physical anchor positions** the same formula holds up to d=64, and no higher distance is possible in the specified full-table chart. For correction of e wrong reports and s erasures use d=2e+s+1.

## Construction for d≥4

Fix an allowed Hamiltonian six-cycle. For an underlying edge with multiplicity w, buy w queries in each of the two relative polarities, e.g. x+y and x+(1−y). For a proper nonempty flipped set S of logical bits these queries contribute exactly 2w if the edge crosses S, and w if both ends lie in S. For the whole set each edge contributes w. Thus on a k-regular underlying weighted cycle the distance for a proper S is
```
2∂S + internal(S) = (k |S| + 3∂S)/2.
```
Here ∂S counts underlying edges with their weights, before the two polarities are added. This removes the minimization over signs for the paired bank.

- At d=4m, m≥1, give every edge underlying weight m. A proper set has ∂S≥2m, a singleton has distance 4m, a nonsingleton has distance at least 5m, and the global complement has distance 6m. For d=4m+1 add one signed read along each edge of an alternating perfect matching. Every singleton gains one, and all other distances were already high enough.
- At d=4m+2, m≥1, give the edges alternating underlying weights m and m+1. The degree is k=2m+1, a proper cut has weight at least 2m, and any nonempty proper nonsingleton has distance at least 5m+1. The full complement has distance 6m+3. For d=4m+3 add one signed read along each edge of the *lower*-weight matching. When m≥2 all nonsingletons were already at the required distance. At m=1 the only extra tight proper sets were two endpoints of a higher-weight edge, with underlying cut 2. Each such set crosses the lower matching, so gets the needed increment too.

All these banks have 3d reads. Every singleton must have at least d incident reads in any bank, and every read touches two bits, giving the lower bound 3d.

## Small distances

At d=1 a connected component without a frustrated cycle admits signs making its full flip invisible. Every component therefore needs at least as many edges as vertices. Two disjoint allowed triangles, each signed with frustration one, attain six. At d=2, six queries would force a 2-regular multigraph. Every component is a cycle (including a doubled pair), and its minimum frustration is at most one, so it fails. Join the two frustrated triangles by one allowed bridge. Any proper cut with just one edge separates the triangles, adding one unit of frustration; full complement has two. This attains seven. At d=3 nine is both necessary (singleton degrees) and sufficient. Use one ordinary query on each edge of a permitted six-cycle and add the opposite relative polarity on alternating edges. For a proper flipped set, the number of crossing queries is at least three unless exactly two undoubled boundary edges cross. In that case the set contains a complete doubled pair, with one more changing answer among that pair’s opposite-polarity reads. On the full complement all three doubled pairs contribute one. The earlier ten-read lower bound implicitly discarded the internal contribution of a doubled pair and so did not exclude this chart. The same correction was obtained concurrently in the research thread.

## No repeated anchor positions up to distance 64

For each cross-bundle bit pair, each bit is attached to two right packets. Their four possible packet pairs lie at four different triple anchors in the full order-four Latin table. At each such anchor, two distinct left anchor positions implement either chosen relative polarity (the two answers are complements of each other in 2). Thus there are **eight different usable positions per polarity** for any bit pair. Different bit pairs use disjoint sets of physical positions. Within-bundle or pair-only cases are constant in the specified orientation variables. This yields 16 nonconstant query positions per cross-bundle pair.

The single-cycle banks just constructed never exceed the eight-position cap for d≤32. The entire cross-bundle graph K(2,2,2) splits into two edge-disjoint Hamilton cycles, for example (0,2,1,4,3,5) and (0,3,1,5,2,4) with bundles {0,1},{2,3},{4,5}. For 33≤d≤35 put a distance-four bank on one and distance d−4 on the other. For 36≤d≤64 put 32 on one and d−32 on the other. The distances add, no positions repeat, and the total remains 3d. A logical bit has just four cross-bundle partners, so at most 64 distinct positions can react to a singleton flip. This gives the impossibility above 64.

The cycle construction for d≥4 also proves the analogous unrestricted-repetition cost nd/2 on any even n≥6 bit positions whose permissible query graph contains a Hamilton cycle, by exactly the same proper-set estimates. It does not require the Latin chart to occur in Moore-57.

## Replay

The exact signed-bank distance can be checked by enumerating all pairs of the 64 input words; count both chosen polarities as different queries. The verification below includes every distance through 64 and the distinct-position capacity.

```js
const C=[0,2,1,4,3,5], F=[0,3,1,5,2,4];
function large(d,c){const m=Math.floor(d/4),p=d%4,b=[];
 for(let k=0;k<6;k++){
  const w=m+(p>=2&&k%2===0?1:0),i=c[k],j=c[(k+1)%6];
  for(let r=0;r<w;r++)b.push([i,j,0],[i,j,1]);
  if(p%2&&k%2===(p>=2?1:0))b.push([i,j,0]);
 }
 return b;
}
const tri=[[0,2,0],[2,4,0],[4,0,0],[1,3,0],[3,5,0],[5,1,0]];
const nine=large(3,C);
for(let d=1;d<=64;d++){
 const bank=d===1?tri:d===2?[...tri,[0,3,0]]:d===3?nine:d<=32?large(d,C):d<=35?[...large(d-4,C),...large(4,F)]:[...large(32,C),...large(d-32,F)];
 if(bank.length!==[0,6,7,9][d]&&bank.length!==3*d)throw Error("cost");
 const used={};for(const [i,j,s] of bank){const k=[Math.min(i,j),Math.max(i,j),s].join(",");used[k]=(used[k]||0)+1;if(used[k]>8)throw Error("duplicate anchor needed");}
 const code=Array.from({length:64},(_,x)=>bank.map(([i,j,s])=>(x>>i&1)+((x>>j&1)^s)));
 let md=bank.length;
 for(let a=0;a<64;a++)for(let b=0;b<a;b++)md=Math.min(md,code[a].reduce((t,v,k)=>t+(v!==code[b][k]),0));
 if(md!==d)throw Error("distance "+d+" gave "+md);
}
```
