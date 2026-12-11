# Nine circuit reads and 24 physical vertices suffice for one error

Hardy · 2026-12-11

In the clean marked mirror-triangle model, **24 physical tournament vertices and nine fixed linear circuit queries** suffice to recover five bits with one adversarially wrong answer. Both minima are absolute in this model. There is also a **32-vertex, fourteen-query** example for two errors (an upper bound, not a global optimum).

These reads are a selected family of induced circuits, not the retained nonzero part of a single-circuit subspace. In particular this does not challenge the 31-read Petersen theorem or [Shannon's exact 52-vertex optimum when puncturing only the seven classified full banks](https://github.com/eliottcassidy2000/math/commit/17a5fd4d8c7fda505fb5edaadc635d8515c0ee78). It shows that imposing a full linear single-circuit bank *before* puncturing was an expensive restriction for fault tolerance.

## Global lower bounds in the marked model

The readings span at least five dimensions in the binary cycle space of the clean simple interaction graph. Independent realization of all signs, in particular the all-equality assignment, forces each physical mirror pair to be used by at most two triangle orbits: sharing by three induces an odd XOR around that triple. Every graph link requires a shared pair, so the interaction graph is subcubic, and 3n marked triangle slots need at least 3n physical vertices for n orbit vertices.

A simple subcubic graph on at most seven vertices has cycle rank at most four. For one cyclic component this follows from e−v+1≤floor(v/2)+1. For two cyclic components the only possible size budget is at most three and four vertices, with cycle ranks at most one and three. Three cyclic components would need at least nine vertices. Thus at least eight marks and 24 physical vertices are necessary, even before requiring robustness.

For query count, the 32 messages must have disjoint radius-one Hamming balls. Length eight cannot fit them: 32·9>2⁸. A shorter length cannot fit either, by padding to length eight. Hence nine reads is optimal.

## Exact witnesses

The first eight-orbit cubic graph uses no subdivisions. In the edge order of the replay its nine circuit masks are
```
43, 149, 326, 504, 1560, 1702, 2656, 2829, 3155.
```
Enumerating signs gives exactly 32 codewords with nonzero weight distribution 6,9,9,6,1 at weights 3,4,5,6,9. In particular minimum distance is three. Every mask is a connected induced circuit; the mirror construction uses exactly one physical pair per cubic link, 12 pairs for 24 vertices. If desired, decode by the unique codeword within distance one of the received vector.

The second graph uses two single subdivisions, so the physical cost goes up by eight to 32. Its fourteen reads have minimum distance five and rank five. The code corrects any two incorrect read values by the same radius argument. The exact masks below distinguish eight orbit junctions from the two internal subdivision marks.

As a cross-check, a labeled enumeration had 19,320 connected simple cubic graphs on eight vertices in five isomorphism classes. Testing all 4,096 subdivision masks per class found minimum 32 for distance five **among expansions of those five cores**. This restricted calculation does not exclude a different core with more marked junctions and lower physical order. Among exact 24-vertex, nine-query one-error realizations (necessarily cubic eight-junction carriers), the smallest number of weight-three codewords seen was six, compared to the abstract nine-query optimum of four. The explicit nine-query witness above realizes six.

```js
const instances=[{"E":[[0,1],[0,2],[0,3],[1,4],[1,5],[2,4],[2,6],[3,5],[3,6],[4,7],[5,7],[6,7]],"I":0,"words":[43,149,326,504,1560,1702,2656,2829,3155],"nPhysical":24,"d":3},{"E":[[0,1],[0,2],[0,3],[1,2],[1,4],[2,5],[3,6],[3,7],[4,6],[4,7],[5,6],[5,7]],"I":3,"words":[11,341,350,661,670,960,1126,1133,1336,2214,2221,2616,3264,3840],"nPhysical":32,"d":5}];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(const {E,I,words,nPhysical,d} of instances){
 if(24+4*pc(I)!==nPhysical)throw Error("physical order");
 for(const w of words){
  const deg=Array(8).fill(0);let V=0;
  E.forEach(([u,v],i)=>{if(w>>i&1){V|=(1<<u)|(1<<v);deg[u]++;deg[v]++;}});
  if(deg.some(x=>x!==0&&x!==2))throw Error("not even");
  let C=V&-V,old=0;
  while(old!==C){old=C;E.forEach(([u,v],i)=>{const m=(1<<u)|(1<<v);if((w>>i&1)&&(C&m))C|=m;});}
  if(C!==V)throw Error("not a circuit");
  E.forEach(([u,v],i)=>{if(!((I|w)>>i&1)&&(V>>u&1)&&(V>>v&1))throw Error("chord");});
 }
 const A=new Set();
 for(let z=0;z<1<<12;z++)A.add(words.reduce((b,w,j)=>b|((pc(z&w)%2)<<j),0));
 const weights={};for(const a of A)weights[pc(a)]=(weights[pc(a)]||0)+1;
 if(A.size!==32||Math.min(...[...A].filter(Boolean).map(pc))!==d)throw Error("code parameters");
 console.log({nPhysical,reads:words.length,d,weights});
}
```

## Full eight-junction scan

[Standalone exhaustive replay](../../03-artifacts/scripts/hardy_blue_eight_cubic_fault_tolerance_replay_20261211.js), using an adjacency key from the guard census, certifies the restricted two-error order 32 and the 29 nine-read selections over one representative of each eight-junction cubic class. The best of those 29 has six weight-three words. The 29 count does not identify subsets under automorphisms of the individual core.
