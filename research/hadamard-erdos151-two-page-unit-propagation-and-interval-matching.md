# Two-page NAE receiver: unit propagation is complete and min-cost matching lifts every feasible word

The selector approach to Erdős #151 requires a red/blue edge coloration of a K4-free graph in which each triangle is nonmonochromatic, with all triangle-free edges red. For the remaining degree-nine repairs, some physical exterior colors are pinned. Riemann's private-edge cut handles many collars, but a different tractable regime admits an exact construction **without any private edge in a triangle**.

**Theorem.** In a finite monotone NAE-3 system with three distinct variables per clause and arbitrary pins, run this elementary propagation:
- a clause with pinned opposite colors is satisfied and removed;
- two equal pinned colors force the third to their opposite;
- an entirely pinned monochromatic clause is a contradiction.

If no contradiction occurs and each remaining free variable occurs in at most two remaining clauses, the pins extend to a valid assignment. In particular for a physical triangle collar in which all free edges have at most two unsatisfied pages, propagation alone decides extendibility. No assumption of planarity, bipartiteness, private pages, or cactus incidence is needed.

## Named constructive proof

After propagation each unsatisfied triangle has either three free edges (no pin), or two free edges and one pinned bit. Build the incidence dual: vertices are the actual unsatisfied triangles; a variable occurring twice is an edge between its two triangle sites; a variable occurring once has a private degree-one dummy vertex as its other endpoint. Free variables without constraints can be arbitrary. A degree-three clause vertex requires both colors; a degree-two clause vertex can tolerate a monochromatic pair only in the color opposite its pin.

Pair two edge incidences at every degree-three vertex (leave the third unpaired); pair the two incidences at every degree-two vertex; leave dummy incidences unpaired. The edges are partitioned into open trails and closed trails by these named local pairings. Any closed trail passing through a degree-three vertex can be joined to the open trail that terminates on its third, unpaired incidence. Replace the local pair by one member of the closed trail plus that incidence, leaving the other member unpaired. The two trails become one open trail, with the same total edge set. Repeat, decreasing the closed-trail count. Every remaining closed trail consists only of degree-two clause vertices. On each open trail alternate colors; every paired clause vertex sees both colors. Do the same on every even closed trail. On an odd closed trail choose one degree-two clause vertex and alternate along the broken trail, choosing its two equal end colors opposite the pin at that vertex. All others see both colors and the distinguished vertex sees both colors including its pin. Restore the removed clauses and previous forced colors. This is explicit and terminates using only the physical edge identities. Unit propagation is a complete obstruction certificate in the stated residual regime.

The monotone hypothesis matters. A general signed Boolean NAE system requires retaining the sign along each incidence; the odd cycle break is still available at its pinned two-free constraint, but no claim about arbitrary signed duplicates is needed here.

## Exact arbitrary weighted repair in the same regime

Now assign a nonnegative flip cost to every physical edge, an old color, and optional pins. Reduce after propagation to the same incidence dual. For a triangle vertex with p pinned red edges, q pinned blue edges and d free edges, its red degree must be in [max(0,1-p), min(d,2-p)]. (The sum of red colors over the original three edges must be 1 or 2.) A dummy vertex has interval [0,1]. Selecting a dual edge means coloring that physical edge red. The objectives are additive, a constant plus a signed cost per selected edge. Hence minimum physical recoloring is exactly a minimum-cost interval-degree subgraph.

For completeness an explicit reduction to weighted perfect matching: at each dual vertex v create U_v slots, of which L_v are mandatory, where [L_v,U_v] is its degree interval. For each dual edge e=uv create two endpoint tokens, with an edge between them (both matched to each other means e not selected); connect each token to all slots at its own vertex (both matched to slots means e selected). Give the selected-token edges half the signed selected cost of e each, and all other edges zero cost. For each optional slot add a dummy linked to it, and let all such dummies form a clique. Add one extra dummy to that clique iff sum L_v is odd. Unused optional slots match their individual dummies; used optional slots free their dummies. In any degree-feasible solution the number of free dummies equals sum selected degrees minus sum L_v plus the added parity dummy, so is even and they can be matched. Conversely a matching pairs every mandatory slot with a token, and either pairs both e tokens with one another or matches both to slots, producing exactly a degree-feasible solution of the same objective cost. Thus even odd dual cycles, and closed two-page surfaces, admit an exact minimum-cost decoder. This does not rely on the prior private-page bipartite gauge.

## Parameterized consequence for the actual high triangle

Given any frozen physical repair region, propagate pins. Branch only on a free variable still occurring in at least three unsatisfied clauses. Propagate after each branch and stop when all remaining free occurrences are <=2. At a stop, either the contradiction is certified or the trail decoder gives an actual lift; for minimum flips use the matching version. In particular if t physical free edges have >=3 pages initially, at most 2^t leaf decisions suffice (later propagation never increases occurrences). This isolates the reader-dependent high-page core and avoids exponential enumeration of all fresh receiver spokes. There can be a global high-page core in a hypothetical degree-nine obstruction; nothing here proves it is absent. This is an exact finite repair theorem, not a proof of the full conjecture.

## Reproducible stress test

A deterministic random read-twice monotone NAE instance generator with n=3..12 variables, random pins, random distinct triples, and each variable's occurrence <=2 was run for 20,000 instances. Exhaustive Boolean enumeration agreed with propagation in every case: 2,821 contradictions and 17,179 extendible instances. The constructive proof above supplies the universal conclusion, not statistical inference.

```js
let seed=913;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/4294967296*n)}
function propagate(C,pin){pin=pin.slice();while(true){let changed=false;for(let c of C){let a=c.filter(x=>pin[x]===0).length,b=c.filter(x=>pin[x]===1).length,u=c.filter(x=>pin[x]<0);if(a&&b)continue;if(u.length===0)return null;if(u.length===1){pin[u[0]]=a?1:0;changed=true}}if(!changed)return pin}}
let checked=0,contrad=0;for(let t=0;t<20000;t++){let n=3+rand(10),d=Array(n).fill(0),C=[];for(let c=0;c<2*n/3;c++){let A=[];for(let i=0;i<n;i++)if(d[i]<2)A.push(i);if(A.length<3)break;let D=[];for(let k=0;k<3;k++)D.push(A.splice(rand(A.length),1)[0]);D.forEach(x=>d[x]++);C.push(D)}
let pin=Array.from({length:n},()=>rand(4)<2?-1:rand(2));let p=propagate(C,pin),ok=false;for(let mask=0;mask<(1<<n);mask++){if(pin.some((x,j)=>x>=0&&x!==((mask>>j)&1)))continue;if(C.every(c=>{let s=c.reduce((s,j)=>s+((mask>>j)&1),0);return s>0&&s<3})){ok=true;break}}if(!!p!==ok)throw {C,pin,p,ok};checked++;if(!ok)contrad++}
console.log({checked,contrad});
```

## Archive mechanisms
- [October loop-five sign-network decomposition](https://github.com/eliottcassidy2000/math/commit/5230f1266aa4363c5169c044c43960459cc98a40): local half-edge signs and closed runs retain actual paired incidences. Here a pairing exchange converts a closed alternating run into an open trail.
- [September Collatz creation-decoder and Kuratowski ear audit](https://github.com/eliottcassidy2000/math/commit/faee6abfcf14eb79fa80a636e1524fd0ca8e9269): the marked path distinguishes a forced physical edge from the entire Boolean pattern; the triangle propagation similarly keeps a literal forced third edge.
- [The 6300 Hoffman–Singleton observer-bank factorization](https://github.com/eliottcassidy2000/math/commit/460f9edf3b5f6bc28a510af68401b680c936e510): one named matching address fixes compatible pentagons at all retained centers; the residual matching here is physical, rather than optimizing an unnamed histogram.
