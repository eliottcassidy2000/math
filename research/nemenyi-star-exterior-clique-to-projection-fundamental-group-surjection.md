# From actual marked-lift loops to projection loops: a surjection with infinite free kernel

2026-12-22. Combine [Riemann's intrinsic clique-complex free rank 2512](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/riemann-star-rank11-clique-complex-free-2512-loop-topology.md), [Erdős's projection order complex free rank 56](https://github.com/eliottcassidy2000/math/blob/2590510f56786948209f31cc0d0cde9ebce13b83/research/erdos-star-klein-radical-carrier-complete-rank11-and-projection-topology.md), and [the actual folded-cube dictionary](https://github.com/eliottcassidy2000/math/blob/3c8e7460a64061bcda733d2fb33db31cc172493d/research/riemann-complete-rank11-metagraph-four-folded-64-cubes.md). The two topologies are not merely different Betti numbers. There is an explicit canonical map between them on the 884 exterior marked spaces.

**Result:** The exterior clique complex retracts to a graph of free rank 2478. Its natural projection induces a surjection F_2478 → F_56 on fundamental groups, with a free kernel of countably infinite rank. On abelianization the kernel has rank 2422; at least 949 independent kernel classes are literal within-fiber cube cycles, not quotient loops. The full intrinsic clique complex adds exactly 34 extra free generators via its attachment to W.

## Intrinsic outside complex
Retain all simplices whose vertices are among the 884 exterior rank11 spaces. The core incidence scan counts:
- 1322 maximal exterior-only K3;
- 102 maximal exterior-only K7;
- 35 K4's obtained from the K7's touching W in a K3.
Different such maximal simplices intersect in at most one vertex, because exterior edges have unique common rank10 face and all exterior-touching triangles share that face. All 884 exterior vertices form a connected graph (verified independently in the source). Collapse each simplex relative to its vertices onto a star in its barycentric subdivision. Distinct stars glue only at original vertices. Contracting one edge per star yields a graph with 884 vertices and 1322·2+102·6+35·3=3361 edges. Its free rank is 3361−884+1=2478. There is no higher homology. Restoring W creates one new contractible simplex and 35 contractible bridges (one per original K7 containing its K3). Each bridge can be collapsed relative to its W triangle and exterior tetrahedron to a single connection between them. Since exterior and W are both connected, 35 bridges contribute 34 extra independent cycles, reproducing 2512.

## The map
Write π(U) for the nonzero projected outside subspace of an exterior U. For every nonempty exterior simplex σ define
    m(σ)=intersection_{U∈σ} π(U).
A direct incidence replay verifies m(σ)≠0 on all 1459 maximal simplices, hence on all their nonempty faces. The counts (maximal simplex size, number of nonzero elements in m) are (4,1):35, (7,1):102, (3,1):426, (3,3):896.
Every nonzero subspace of any surviving projected space survives, because all three-point projective lines in the four planes are present and all points of every line are present. Thus m(σ) is a vertex of the projection order complex. If σ⊂τ then m(σ)⊃m(τ), an order-reversing map of face posets. The induced simplicial map from the barycentric subdivision of the exterior clique complex is the claimed projection. Unlike simply mapping each endpoint of an edge, it preserves comparison when two same-dimensional projections intersect but are incomparable.

Each point-line or line-plane edge of the order complex has at least one ACTUAL cross-shell lift edge; verified all 183 point-line and all 28 line-plane flags, no missing flag. On crossing such a lift edge the image under m travels exactly along the corresponding comparable flag (one collapsed segment). Any point-plane order edge is homotopic to a point-line-plane path through an intermediate line, since the chain is a filled triangle.

The fiber over a point is K4, over a line Q3, over a plane folded Q7. All are connected. Given any loop in the projection complex, replace point-plane steps with two-step flags. Lift each flag to a marked edge. Connect consecutive edge endpoints within their common fiber, which maps to a constant projection. Also join final and initial lifts at the base fiber. This constructs an exterior loop mapping onto the original loop up to homotopy, proving surjectivity on π1. Since the target free group has rank56, choose one lifted loop for each free generator: this proves the epimorphism splits. The corresponding abelian kernel has rank 2478−56=2422.

The group-theoretic kernel is NOT free of rank2422. It is a nontrivial normal subgroup of infinite index in a finite-rank free group. The associated connected regular graph covering has infinitely many deck translates of a reduced nontrivial cycle, while a finitely generated subgroup would have a finite core containing every such cycle. Therefore its free rank is infinite, and countability of the original free group makes it countably infinite. This distinguishes the abelian repair budget from the full path-memory group.

## Literal erased cycles
The 61 Q3 fibers each have β1=12−8+1=5; the four folded-Q7 fibers each have β1=224−64+1=161. Both are triangle-free. Their fiber edges are contained in unique maximal clique stars, with at most two vertices from any one such fiber per clique (otherwise there would be a fiber triangle). Thus each fiber graph is embedded, after edge subdivision through the star center, in the incidence graph model of the exterior clique complex. Graph cycle spaces inject under graph inclusion. Distinct fibers may share a star center but have disjoint half-edge supports (each original vertex belongs to only one fiber); hence the 61·5+4·161=949 cycle generators are independent in H1 of the exterior complex. All map to zero under m, because same-fiber simplices project to that one space. These are actual erased integral homology directions, not the raw cycle counts of K4, whose filled tetrahedron is contractible. Thus at least 949 of the 2422 erased abelian directions can be attributed to literal fiber loops. The remainder concerns mixed attachments; no basis identification for them claimed.

## Replay
Use the 899 vertices returned by the [marked-space census replay](https://github.com/eliottcassidy2000/math/blob/be2d631c950eb5cd93cf2cdd1d753fda81c34302/research/nemenyi-star-full-rank11-metagraph-distance-spectrum-pythagorean-dual-bound.md), with fields v (quotient basis), l (outside dimension), cb (projected basis). The following checks all maximal simplex meetings and all comparable cross flags, and the within-fiber edge counts:
```js
let V=v, P=V.map(u=>new Set(Array.from({length:1<<u.cb.length},(_,j)=>u.cb.reduce((a,b,k)=>j>>k&1?a^b:a,0)).slice(1))),keys=V.map(u=>u.cb.join(",")),ext=V.map((_,i)=>i).filter(i=>V[i].l>0),inc=new Map,adj=V.map(()=>new Set);
for(let i of ext){let pts=Array.from({length:7},(_,j)=>V[i].v.reduce((a,x,k)=>(j+1)>>k&1?a^x:a,0));for(let a of pts)for(let b of pts)if(a<b&&b<(a^b)){let key=[a,b,a^b].join(",");if(!inc.has(key))inc.set(key,[]);inc.get(key).push(i)}}
let clq=[...inc.values()].filter(x=>x.length>=2),meetHist={},fiberEdges=new Map,flagTypes={},counts={};
for(let L of clq){for(let i of L)for(let j of L)if(i!==j)adj[i].add(j);let inter=[...P[L[0]]].filter(x=>L.every(i=>P[i].has(x)));if(!inter.length)throw Error("empty");let k=L.length+":"+inter.length;meetHist[k]=(meetHist[k]??0)+1;let h={};for(let i of L)h[keys[i]]=(h[keys[i]]??0)+1;for(let [k,n] of Object.entries(h))if(n>1)fiberEdges.set(k,(fiberEdges.get(k)??0)+n*(n-1)/2)}
let distinct=[...new Map(ext.map(i=>[keys[i],{l:V[i].l,p:P[i]}])).entries()];
for(let [k,a] of distinct)for(let [l,b] of distinct)if(b.l===a.l+1&&[...a.p].every(x=>b.p.has(x))){let typ=a.l+":"+b.l;counts[typ]=(counts[typ]??0)+1;let ok=ext.some(i=>keys[i]===k&&[...adj[i]].some(j=>keys[j]===l));if(ok)flagTypes[typ]=(flagTypes[typ]??0)+1;else throw Error("missing flag")}
return {meetHist,counts,flagTypes,fiberHist:[...fiberEdges].reduce((h,[k,n])=>{h[n]=(h[n]??0)+1;return h},{})};
```
The fiber edge histogram is 35 of size6, 61 of size12, and four of size224.

## Three historic mechanisms
- [March tournament H-fiber nerve S85](https://github.com/eliottcassidy2000/math/commit/b5c008d5ba5c0d81e688ed5d8aa305b7df3d0875) keeps actual common-neighbor simplices instead of identifying all score-level sets. The present map preserves genuine face intersections via barycentric subdivision, not just a graph quotient.
- [March tournament coset-space tower S176](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) distinguishes the meanings of several successive quotients. Here projection forgets the physical lift but admits a split map on fundamental groups whose kernel is highly nontrivial; the quotient is not a covering.
- [Fixed-quotient nonabelian surface flux](https://github.com/eliottcassidy2000/math/commit/d035b59413f7434dad66c9da7b131a40a20fb96c) requires retaining global loop data beyond local repaired face flux. Here the 949 literal erased fiber cycles give concrete missing global directions, and the infinite free kernel shows abelian rank alone cannot price noncommutative path memory.

This establishes a particular marked-to-projected topology comparison, not a claim about wild embeddings, ambient complements or all rank-ten spaces.
