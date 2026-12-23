# Note 219: exact bounded-move pin threshold for tournament score layers

2026-12-23. Source: [000219 polyhedron diameter](https://github.com/anthropics/crypto-notes/tree/main/notes/000219-polyhedron-diameter-bound). Read mathematical TeX sections layers, colors, counting, dichotomy, partition, rounds, diameter and limits, as well as README. The source proves a subquasipolynomial diameter upper bound for connected layer families, via links, weighted face partition functions, positive correlation and multiscale scarcity. No Lean build rerun here. This transfer addresses the prerequisite of *intersection-preserving connectivity* rather than applying the general bound to a graph without verifying its assumptions.

## Induced cycle theorem

Let G be a finite undirected simple graph. Consider orientations of G with a specified labelled outdegree vector. A move is simultaneous reversal of a directed simple cycle of length at most k. Then every nonempty score fiber has a connected move graph if and only if G has no induced cycle longer than k. For forests this means all score fibers are singletons, so k=0 is sufficient; graphs containing any cycle have k>=3. This is a uniform statement over score vectors, not a claim about the least move size for each specific fiber.

Sufficiency: For two orientations with the same scores, their differing arcs, directed as in the first orientation, form an Eulerian subgraph. Split into edge-disjoint directed simple cycles. Reversing each gives the second orientation. A directed cycle C with an available chord can be reversed without permanently touching the chord: its chord and one of its two directed sides form a directed cycle; reverse that one, then the other side plus the now reversed chord is directed. Reverse the latter. The chord has its old orientation and exactly C was reversed. Both smaller cycles have strictly smaller length; recursively split until each is induced in G or of allowable size. The proof constructs a walk, not merely a cycle-space identity. A cycle of length l uses at most l-2 leaf moves, since the two split lengths sum to l+2. In particular this gives at most |E(G)|-2 moves between distinct endpoints even with the induced-cycle cap, and |E(G)|/3 moves with unrestricted cycle length.

Necessity: For an induced cycle C of length l>k, choose an orientation in which C is cyclic, edges outside C are oriented by a linear order, and every edge between outside vertices and C points toward C. Then every directed cycle lies in C, whose only directed cycle is C itself. The state is isolated for k<l but reversing C yields a different orientation of the same scores. This also works when fixed arcs of an ambient tournament already have prescribed directions chosen for the construction.

## Exact pin-count threshold

In K_n choose an arbitrary set of at most b pinned arcs and fix both their directions and the full labelled score vector. The residual free graph F is K_n minus the pinned edges. The necessary and sufficient **worst-case** move cap to connect every such nonempty fiber (n>=3) is

    k(n,b) = min(n, floor((3+sqrt(9+8b))/2)).

Indeed, an induced l-cycle in F requires all l(l-3)/2 chords to be pinned. Conversely exactly that many pins produce the free induced l-cycle by deleting its chords; orient all remaining free edges outside the chosen cycle by the construction above, and assign the chord pins arbitrary orientations. The fixed orientations simply subtract fixed contributions to the vertex scores. Sharpness then follows.

The pin thresholds for arities 3,4,5,6,7,8,9 are 0,2,5,9,14,20,27. Thus one pin is safe for triangle moves, two can already force a quadrilateral, and five can force a pentagon. For a completely specified *common face* of two orientations, the full intersection-preserving property requires all cycle lengths up to n, since arbitrary many pins are allowed. For b-limited pinning there is a precise local substitute. This distinguishes note 219's unbounded face condition from bounded-budget movement connectivity; no novel general polyhedron diameter bound is asserted.

## Finite verification

All 1024 free graphs on five named vertices, 59049 pairs (free graph, orientation), and 6144 graph/cap checks for cap 0...5 were exhaustively replayed. The histogram of threshold k was: 0:291, 3:531, 4:190, 5:12. For each graph, score classes were grouped explicitly, union-find joined all orientations related by a permitted directed cycle reversal, and the predicted cap was obtained independently by direct induced-cycle enumeration.

Replay:
```js
let n=5,es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
let N=1<<es.length,idx=(i,j)=>es.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));let cyc=[];
function P(path){if(path.length>=3&&path[1]<path.at(-1)){let mask=0,ori=0,all=0;for(let i=0;i<path.length;i++){let a=path[i],b=path[(i+1)%path.length],z=idx(a,b);mask|=1<<z;if(a<b)ori|=1<<z;for(let j=i+1;j<path.length;j++)all|=1<<idx(a,path[j]);}cyc.push({k:path.length,mask,ori,chord:all^mask})}for(let v=path[0]+1;v<n;v++)if(!path.includes(v))P([...path,v])}
for(let i=0;i<n;i++)P([i]);
let count=0,states=0,checks=0,hist={};
for(let g=0;g<N;g++){let C=cyc.filter(c=>(c.mask&g)===c.mask),k=Math.max(0,...C.filter(c=>!(c.chord&g)).map(c=>c.k));let ss=[];for(let s=g;;s=(s-1)&g){ss.push(s);if(!s)break}states+=ss.length;let roots=new Map(ss.map(s=>[s,s]));let find=s=>roots.get(s)===s?s:(roots.set(s,find(roots.get(s))),roots.get(s));let group=new Map();for(let s of ss){let d=Array(n).fill(0);for(let z=0;z<es.length;z++)if(g>>z&1)d[es[z][s>>z&1?0:1]]++;let key=d.join(",");if(!group.has(key))group.set(key,[]);group.get(key).push(s)}for(let h=0;h<=n;h++){for(let c of C.filter(c=>c.k===h))for(let s of ss)if((s&c.mask)===c.ori||(s&c.mask)===(c.ori^c.mask))roots.set(find(s),find(s^c.mask));let ok=[...group.values()].every(a=>a.every(s=>find(s)===find(a[0])));if(ok!==(h>=k))throw Error(`${g} ${h} ${k}`);checks++}hist[k]=(hist[k]||0)+1;count++}
console.log({count,states,checks,hist});
```

## Archival bridges

* [March 8 S41](https://github.com/eliottcassidy2000/math/commit/2c50018e239a709d1e28ff055ef0d49bce1226e8): cone reduction of tournament 2-cycles and junk faces. The chord split is a constructive analogue in a different chain system; if the chord is pinned it is precisely the unavailable filling face.
* [March 13 THM-159](https://github.com/eliottcassidy2000/math/commit/f4f44191944216505ebba498cf039ad016d16eb7): length-k cycle indicator has degree k-1. A k-cycle can be forced as the minimum move by k(k-3)/2 pins, without elevating the certificate degree of shorter allowed cycles.
* [Five-column majority flop tax](https://github.com/eliottcassidy2000/math/commit/5332197dfe121384e688d03b95ec4453550c9ebe): a distinct chordless five-site obstruction; the new five-pin pentagon is a structural, not merely numeric, correspondence.
* Peer Hardy's [off-diagonal rank-one cubic seams](https://github.com/eliottcassidy2000/math/commit/df8b12deeff16ce7d39f936d1ac2dab50953dd84) have analogous cycle obstructions in a bipartite toric model. Riemann's regular score triangle-line subcube has many local moves before pinning, whereas even a small strategically arranged pin set can require a different move arity on some full score fiber. The latter is not a counterexample to his restricted independent-line construction.
