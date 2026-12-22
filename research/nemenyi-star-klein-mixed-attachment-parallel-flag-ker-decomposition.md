# The mixed-attachment kernel splits into 549 + 868 parallel returns and 56 plane loops

2026-12-22. Continue [the exterior-to-projection epimorphism](https://github.com/eliottcassidy2000/math/blob/a5f4ad682810d1b3a331fb1f5dd3a959be44dd97/research/nemenyi-star-exterior-clique-to-projection-fundamental-group-surjection.md): F_2478→F_56, 949 identifiable within-fiber cycles and 1473 unresolved mixed-attachment directions. Parmenides' spanning-tree deletion isolates the latter. They now have a literal incidence multiplicity decomposition:
    1473 = 183·(4−1) + 28·(32−1) + 4·14
         = 549 + 868 + 56.
In fact the full exterior clique-complex projection is equivalent on free groups to forgetting 949 local cube loops, 549 point–line parallel returns, 868 line–plane parallel returns, and 56 plane-cone loops. The surviving 56 loops are the actual projection complex, agreeing with the [incidence twin](https://github.com/eliottcassidy2000/math/blob/3ea98263b0d2af6804c7098a420d8fdf22b4679c/research/shannon-klein-full-lift-flag-homotopy-and-projection-incidence-twin.md). This gives a concrete complete decomposition of the erased ordinary homology and, after basing, four free families in the kernel cover.

## Private centers remove the ambiguity of shared clique centers
Start from the clique-star incidence graph of 884 marked vertices and 1459 centers (2343 vertices, 4820 half-edges). Each original vertex is labelled by its projected nonzero subspace (100 different fibers). For each center c and distinct incident label F, insert a private vertex c_F, reattach the half-edges to F's vertices at c_F, and add edge c_F→c. This is a graph expansion, not a quotient: contracting the disjoint added trees recovers the old graph. Each private fiber now has its own vertices and all its original intra-fiber adjacency, via private clique centers, plus degree-one leaves. The 35 K4 fibers have zero cycle rank in this clique-star model; Q3 and FQ7 have ranks 5 and 161. Contract independent spanning trees within the disjoint private fibers, retaining the 949 cycles as loop edges. This produces a vertex for each label F, 1459 common centers, and one edge per distinct incident pair (c,F), as well as the local loop edges. The projection maps local loops to a point.

Exact center profiles from the actual marked census:
|number of centers| incident marked vertices|distinct projected labels and their dimensions|
|---:|---:|---|
|35|4|one point|
|102|7|one point, three lines|
|426|3|one point, one line|
|896|3|one line, one plane|

At each center, the smallest-dimensional incident label is unique and is contained in every other incident label. Contract its incident edge; the other edges become literal comparable projection flags. (The one-label centers become leaves and disappear.) Before contracting, there are 3087 distinct (c,F) edges; afterward 1628 flag edges on 100 vertices. This graph has rank1529, as also obtained by deleting 949 fiber cycles from the exterior.

## Two exact parallel multiplicity laws
The 1628 flags are not an arbitrary multigraph. The incidence replay gives:
- EACH of the 183 distinct point–line flags has precisely **4** parallel edges;
- EACH of the 28 distinct line–plane flags has precisely **32** parallel edges.
Thus keeping one edge per flag deletes exactly 549+868 edges, leaving the simple Hasse graph, 100 vertices, 211 edges, rank112. Every deletion has the parallel retained edge as a replacement path with the same projected path. Each restored parallel edge contributes one independent free return. This is stronger than equating the counts 1473 and 1529−56: the entire remaining kernel has a local multigraph model.

## The final 56 erased loops
Each of the four projected planes has a Hasse subgraph with 7 points, 7 lines, and one plane vertex, 21 point–line edges plus 7 line–plane edges, hence rank14. Different plane blocks share only a point and no edge. Every edge incident to an internal line of a plane lies in that block (all its points and its unique upper plane), so the subgraph meets the rest only in points. The corresponding order subcomplex is a cone with the plane as apex, contractible. Replace each block by a chosen spanning tree on its 15 vertices; the full projection complex retracts onto the resulting graph up to relative homotopy. The 4·14=56 deleted chords all have replacement paths inside their contractible cones. The final graph has 100 vertices and 155 edges, free rank56.

This provides an explicit simultaneous choice of generators. At each deletion stage, the remaining graph is connected and the replacement paths have the same projected homotopy classes. Restore deleted edges in reverse order, each creating a free loop represented by the deleted edge followed by its replacement path, based through the remaining graph. Thus
    F_2478 ≅ F_56 * F_949 * F_549 * F_868 * F_56,
with projection onto the first factor under the explicit generators. (The order of factors is immaterial.) The kernel is freely generated by deck translates of the four erased families: their ranks over Z[F_56] on kernel abelianization are 949,549,868,56. The underlying ordinary H1 erased rank is 2422, while the nonabelian kernel has countably infinite rank. This identifies the entire erasure accounting, not only a lower bound on its generators.

## Replay
Obtain v, the exact 899 core vertices with fields l,v,cb, from the [full marked census replay](https://github.com/eliottcassidy2000/math/blob/be2d631c950eb5cd93cf2cdd1d753fda81c34302/research/nemenyi-star-full-rank11-metagraph-distance-spectrum-pythagorean-dual-bound.md). The following enumerates the exterior clique-star centers and multiplicities.
```js
let inc=new Map;
for(let i=0;i<v.length;i++)if(v[i].l>0){
 let pts=Array.from({length:7},(_,j)=>v[i].v.reduce((a,x,k)=>(j+1)>>k&1?a^x:a,0));
 for(let a of pts)for(let b of pts)if(a<b&&b<(a^b)){
  let key=[a,b,a^b].join(",");if(!inc.has(key))inc.set(key,[]);inc.get(key).push(i);
 }
}
let h={},sum=0,flags=new Map;
for(let L of inc.values())if(L.length>=2){
 let F=new Map;for(let i of L)F.set(v[i].cb.join(","),v[i].l);
 let labels=[...F.entries()].sort((a,b)=>a[1]-b[1]),k=L.length+":"+F.size+":"+labels.map(u=>u[1]).join(",");
 h[k]=(h[k]??0)+1;sum+=F.size;
 if(labels.length<2)continue;
 let a=labels[0],basis=a[0].split(",").map(Number);
 for(let b of labels.slice(1)){
  if(a[1]+1!==b[1])throw Error("nonconsecutive");
  let V=b[0].split(",").map(Number),span=Array.from({length:1<<V.length},(_,j)=>V.reduce((s,x,i)=>j>>i&1?s^x:s,0));
  if(!basis.every(x=>span.includes(x)))throw Error("not comparable");
  let k=a[0]+"|"+b[0];flags.set(k,(flags.get(k)??0)+1);
 }
}
let mult={};for(let [k,n] of flags){let [a,b]=k.split("|"),typ=a.split(",").length+":"+b.split(",").length+":"+n;mult[typ]=(mult[typ]??0)+1}
return {h,sum,mult,edges:[...flags.values()].reduce((a,b)=>a+b,0)};
```
Result: profiles as above, sum3087, mult={1:2:4→183,2:3:32→28}, edges1628.

## Three new archival connections
- [July Krenn perfect-matching line-multigraph parity](https://github.com/eliottcassidy2000/math/commit/deeaf80c2431022e5489d509ec51a3aa6185dc67) keeps parallel complement lines rather than simple adjacency; here 4 and 32 are actual parallel flag multiplicities, not just a parity count.
- [October Pac-man chessboard line-multigraph gluing](https://github.com/eliottcassidy2000/math/commit/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9) distinguishes actual unfolded seam moves from their projected ends. The private-center construction keeps individual seams until the precise parallel-return families have been charged.
- [March eleven perspectives on the merged metagraph](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc) proposed a fiber-bundle viewpoint for tournament compression. Here there is a literal two-level multigraph after fiber contraction, then plane-cone collapse; the map is not a covering or principal bundle, but the free-factor accounting makes its failure precise.
