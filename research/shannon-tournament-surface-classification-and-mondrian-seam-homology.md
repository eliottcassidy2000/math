# Tournament surfaces: an exact 3–5–6–7 classification and Mondrian seam homology

## 1. Fill cyclic triangles, not transitive closure

For a tournament T on n vertices form the simplicial complex C(T) whose 1-skeleton is the complete graph and whose 2-simplices are exactly the directed 3-cycles. Assume it is a compact connected 2-manifold, possibly with boundary (in particular every edge belongs to one or two cyclic triangles, and links are connected paths or cycles).

**Theorem.** Up to tournament isomorphism the complete list is:

| n | tournament | cyclic faces | boundary edges | surface |
|---:|---|---:|---:|---|
| 3 | directed triangle | 1 | 3 | disk |
| 5 | regular cyclic tournament | 5 | 5 | Möbius band |
| 6 | Paley(7) minus one vertex | 8 | 6 | once-punctured torus |
| 7 | Paley(7) | 14 | 0 | torus |

There is no four-vertex or larger-order example. This is a precise 3→5 geometric transition with a forced six-vertex intermediate to a torus, rather than a statement that arbitrary tournaments are surfaces.

**Proof of order restriction.** The link at each vertex is bipartite: its two shores are the in- and out-neighbors because a directed triangle through the vertex uses one of each. For odd n there are an even number n−1 of link vertices, so both a connected path and a cycle have equal shores. Hence T is regular. The exact number F of cyclic triangles is
[
F=\binom n3-\sum_v\binom{d^+(v)}2=\frac{n(n^2-1)}{24}.
]
Writing E=\binom n2 and B for the number of boundary edges, the incidence relation is 3F=2E−B. Thus B=n(n−1)(7−n)/8≥0, forcing odd n=3,5,7. For even n the links have odd order and cannot be bipartite cycles; every vertex lies on the boundary, so B=n. The two shore sizes differ by one and outdegrees are n/2 or n/2−1 in equal quantities. The triangle count is F=n(n²−4)/24. Hence 2E−3F=n gives n²−8n+12=0, with n=2 or 6; order 2 has no triangular surface, leaving 6.

**Identification.** At order five the regular tournament is unique: indeed choose v with out-neighbors a,b (a→b) and in-neighbors c,d (c→d). Scores force b→c,d, a→c and d→a; this is the cyclic tournament with positive steps 1,2 mod5. Its triangles have steps 1,2,2; every step-1 edge is in one triangle, every step-2 edge in two. Its vertex links are paths. The boundary is the step-1 pentagon and Euler characteristic is 0; connected boundary forces the Möbius band.

At order six, the six links are paths on five vertices, so their endpoints are in the larger shore. High-score (3-out) vertices have both boundary edges outgoing, low-score (2-out) vertices have both incoming. Add one vertex v, with arcs from v to the high-score vertices and from the low-score vertices to v. Exactly the boundary triangles are capped, because the old boundary arcs are high→low. Each new edge is in two cyclic triangles since each boundary vertex has two incident boundary edges. The regular order-seven tournament now has all edges in two cyclic triangles.

At order seven, fix v and write its out- and in-neighbors A,B (each of size 3). The link is a bipartite 6-cycle, so the reverse arcs B→A are a perfect matching b_i→a_i. The scores force a cyclic triangle within each of A and B. Put a_i→a_(i+1); then the condition of two cyclic triangles on each cross arc a_i→b_j forces b_i→b_(i−1), the opposite triangle orientation. This uniquely describes the Paley(7) tournament. Its cyclic faces are the two translation orbits of the step triples (1,2,4) and (1,4,2) on F7. Each directed edge occurs once in each orbit; orient the faces of one orbit oppositely to the other to get an oriented surface. Euler characteristic is 7−21+14=0, so it is a torus. Deleting a vertex removes a triangulated disk (its open star), giving a once-punctured torus. This proves the six-vertex uniqueness as well.

The 5-tournament cannot appear as an induced tournament in the 7-tournament: each pair deleted from Paley(7) has one common out-neighbor and one common in-neighbor, so the five remaining scores are not all 2. Topologically an orientable torus cannot contain a Möbius subsurface. The fix is not to force a false nested inclusion. The Möbius orientation cover is an annulus, allowing a genuine topological passage to a torus by gluing its boundary circles. In a solid-torus embedding, an odd-twisted Möbius band's boundary is a (2,odd) torus knot; the five-half-twist choice gives T(2,5), but this framing is additional data not forced by the abstract complex.

## 2. Automorphisms and the degree-two to degree-three geometry

The boundary pentagon and complementary pentagram partition the ten edges of K5. Five is the unique odd cycle length whose graph complement is also a cycle (n−3=2). Keeping the two cycles as separate layers and matching identical labels yields the Petersen graph, the cubic Moore graph of diameter 2. Thus the same five-tournament has a literal degree-two pair of circles, a Möbius cyclic-triangle surface, and a cubic degree-three seam expansion.

A simplicial automorphism of any surface C(T) in the list preserves or reverses the original orientation globally: on a cyclic triangle it must do one or the other, and two faces sharing an edge have the same choice. The dual triangle adjacency graph is connected and every edge occurs, so the one sign propagates. Each of the four cases is self-converse.

| n | Aut(T) | Aut(C(T)) (forget arc signs) | ordinary iterates of Aut(T) |
|---:|---|---|---|
| 3 | C3 | S3 | C3→C2→1 |
| 5 | C5 | D10 | C5→C4→C2→1 |
| 6 | C3 | S3 | C3→C2→1 |
| 7 | C7⋊C3 | C7⋊C6 | 21→42→42… |

The order-seven result follows because the stabilizer of a vertex rotates its two matched triangles and has size 3; translations give size 21. Deletion at order six has the same stabilizer by the unique cap extension. The converse involution is x↦−x on F7, fixing the deleted vertex. Aut(D10) is AGL1(5) of order20 and complete. AGL1(7) of order42 is likewise complete: its characteristic translation subgroup determines the quotient scalar action, and scalar/translation conjugations realize all resulting automorphisms. Thus forgetting orientation radically changes the automorphism tower even though it preserves the underlying cyclic-triangle complex.

The reachability Alexandrov topology is different: any tournament condenses to a chain of strongly connected components, giving a contractible chain quotient (indiscrete for strong tournaments). It cannot retain the torus/Möbius homology. The face-incidence topology of a subdivision of C(T), on the other hand, has order complex homeomorphic to its barycentric subdivision. It retains the topology in an actual finite register. Discrete and indiscrete are extremes, not a linear classification of all topologies.

The planar-to-spherical regular map dictionary has the same duality split: 1/p+1/q=1/2 gives (3,6),(4,4),(6,3); >1/2 gives (3,3),(3,4),(4,3),(3,5),(5,3). Thus the three Euclidean tilings and five spherical solids have one self-dual object plus either one or two converse pairs. This curvature identity is distinct from, but compatible with, the tournament-surface classification above.

## 3. Exact Mondrian contact homology

A convex polygonal tiling of a disk into n tiles admits the cellular dual graph of positive-length contacts, with a polygonal dual face for each interior junction. If all interior junction faces are retained, the dual cell complex is contractible. Keep only the faces of degree 3, i.e. triple junctions. If x interior junctions have degree at least 4, the resulting complex is a deformation retract of the disk with x small disjoint open disks removed (take one inside each omitted dual polygon and retract to its boundary). Hence H1=Z^x. The corresponding full torus after opposite-side identification has H1=Z² when no faces are omitted, and H1=Z^(x+1) when x≥1. There is one global meridian relation, not an independent extra charge for every puncture. The statement also holds with repeated incidences at a seam because one may subdivide the dual cell complex before taking the punctures.

For rectangular tilings this has an especially clean contact-only description: pairwise-intersecting axis-aligned rectangles share a point (coordinate intervals are Helly), and three pairwise **positive-length** contacts meeting there constitute a T-junction, not opposite quadrants of a four-way cross. Thus the side-contact clique complex fills exactly the triple junctions. A four-way junction gives a C4 in that graph; adding a diagonal and its two triangles fills its cycle, adding both diagonals gives the complete set of six pair relations, and recording the four-way common intersection gives the nerve tetrahedron. For general convex parallelograms use the actual junction faces rather than assuming pairwise intersection implies common intersection.

Exact BigInt incidence scans of the linked CSV certificates give:

| canvas | tiles | side-contact edges | triple interior | four-way interior | disk H1 rank |
|---|---:|---:|---:|---:|---:|
| [24 Mondrian](https://github.com/platers/mondrian-problem/blob/main/perfect/solution24.csv) | 24 | 58 | 35 | 0 | 0 |
| [42 crossing](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/four-way-junction/cross42.csv) | 42 | 110 | 68 | 1 | 1 |
| [126 hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/side-1996131020083200/hexagon-126.csv) | 126 | 349 | 224 | 0 | 0 |

The 42-square junction is precisely tiles 12,13,35,39. There are two point-only contacts, and all 68 triangles in the side graph are triple junctions. These counts are for the exact published examples, not minima over tilings.

Glue opposite canvas sides via translations (for axial hex coordinates use lattice generators (2N,−N),(−N,2N)). At a side cut that occurs on only one of the two identified edges, the other side contributes a single tile sector. The square corners form one orbit, the hexagonal corners two orbits. The actual torus incidence counts after gluing are:

| canvas | trivalent vertices | four-valent | six-valent | all dual edges | H1 rank with only triple faces |
|---|---:|---:|---:|---:|---:|
| 24 | 46 | 1 | 0 | 71 | 2 |
| 42 | 80 | 2 | 0 | 124 | 3 |
| 126 | 248 | 0 | 1 | 375 | 2 |

The 24 and 126 examples acquire one omitted junction each from closing the canvas, but their first homology rank remains two: a single puncture meridian is null-homologous. The 42 example retains its pre-existing crossing and acquires a second at the identified canvas corners, giving exactly **one** extra independent homology direction over the torus. A relative seam mark, not a scalar count of pair contacts, is the correct predictor.

## 4. Reproduction

Read the three exact CSVs above, no floating-point geometric comparisons. The functions below compute incident tile sectors at every tile vertex, edge contacts from at least two shared distinct points, and identified boundary-vertex groups. The published integer tiling certificates supply actual disjointness/coverage. This code checks their incidence consequences, not their global minimality.

```js
function audit(csv,hex){let rows=csv.trim().split(/\r?\n/).slice(1).map(l=>l.split(","));let polys=rows.map(r=>{let z=r.slice(1).map(BigInt);return !hex?[[z[0],z[1]],[z[0]+z[2],z[1]],[z[0]+z[2],z[1]+z[3]],[z[0],z[1]+z[3]]]:Array.from({length:4},(_,i)=>[z[2*i],z[2*i+1]])});let n=polys.length, N=polys.flat().reduce((m,[x,y])=>[x,y,x+y,-x,-y,-x-y].reduce((a,b)=>a>b?a:b,m),0n);if(!hex)N=polys.flat().reduce((m,[x,y])=>x>m?x:y>m?y:m,0n);let keys=new Map;for(let p of polys)for(let v of p)keys.set(v.join(","),v);
function on(p,v){let pos=false,neg=false,zero=false;for(let i=0;i<4;i++){let a=p[i],b=p[(i+1)%4],d=(b[0]-a[0])*(v[1]-a[1])-(b[1]-a[1])*(v[0]-a[0]);if(d>0n)pos=true;else if(d<0n)neg=true;else zero=true;if(pos&&neg)return false}return zero}
let ec=new Map,interior={},boundary={},junctions=[],max=0;for(let [key,v] of keys){let T=[];for(let i=0;i<n;i++)if(on(polys[i],v))T.push(i+1);let b=hex?[v[0],-v[0],v[1],-v[1],v[0]+v[1],-v[0]-v[1]].includes(N):v.some(x=>x===0n||x===N);let hist=b?boundary:interior;hist[T.length]=(hist[T.length]??0)+1;if(!b&&T.length>=4)junctions.push([key,T]);for(let a=0;a<T.length;a++)for(let b=a+1;b<T.length;b++){let k=T[a]+","+T[b];ec.set(k,(ec.get(k)??0)+1)}}
let edge=[...ec].filter(([k,c])=>c>=2).map(([k])=>k),eset=new Set(edge),tri=0;for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)if(eset.has(i+","+j))for(let k=j+1;k<=n;k++)if(eset.has(i+","+k)&&eset.has(j+","+k))tri++;
let F=Object.values(interior).reduce((s,x)=>s+x,0),chi=n-edge.length+F;return {n,N:String(N),edge:edge.length,pointOnly:ec.size-edge.length,interior,boundary,tri,F,chi,edgeRank:edge.length-n+1,localTriangleRank:interior[3]??0,junctions}}
function torusAudit(csv,hex){let rows=csv.trim().split(/\r?\n/).slice(1).map(l=>l.split(","));let polys=rows.map(r=>{let z=r.slice(1).map(BigInt);return !hex?[[z[0],z[1]],[z[0]+z[2],z[1]],[z[0]+z[2],z[1]+z[3]],[z[0],z[1]+z[3]]]:Array.from({length:4},(_,i)=>[z[2*i],z[2*i+1]])});let n=polys.length,N=polys.flat().reduce((m,[x,y])=> (hex?[x,y,x+y,-x,-y,-x-y]:[x,y]).reduce((a,b)=>a>b?a:b,m),0n);let keys=new Map;for(let p of polys)for(let v of p)keys.set(v.join(","),v);function on(p,v){let pos=false,neg=false,zero=false;for(let i=0;i<4;i++){let a=p[i],b=p[(i+1)%4],d=(b[0]-a[0])*(v[1]-a[1])-(b[1]-a[1])*(v[0]-a[0]);if(d>0n)pos=true;else if(d<0n)neg=true;else zero=true;if(pos&&neg)return false}return zero}
let interior={}, seam=new Map,mod=(a,m)=>(a%m+m)%m;for(let [key,v] of keys){let T=[];for(let i=0;i<n;i++)if(on(polys[i],v))T.push(i+1);let [x,y]=v, b=hex?[x,-x,y,-y,x+y,-x-y].includes(N):v.some(x=>x===0n||x===N);if(!b){interior[T.length]=(interior[T.length]??0)+1;continue}let k=hex?[mod(2n*x+y,3n*N),mod(x+2n*y,3n*N)].join(","):[mod(x,N),mod(y,N)].join(",");let a=seam.get(k)??[];a.push([key,T]);seam.set(k,a)}
let sh={},marked=[];for(let [k,a] of seam){let corner=a.length>2, d=a.reduce((s,x)=>s+x[1].length,0)+(a.length===1?1:0);sh[d]=(sh[d]??0)+1;if(d>=4)marked.push({orbit:k,sectors:d,parts:a});}
let hist={...interior};for(let [k,v] of Object.entries(sh))hist[k]=(hist[k]??0)+v;let F=Object.values(hist).reduce((s,x)=>s+x,0),holes=Object.entries(hist).filter(([k])=>+k>=4).reduce((s,[k,v])=>s+v,0);
return {n,N:String(N),interior,seam:sh,hist,F,edges:n+F,holes,H1:holes?holes+1:2,marked}}
// supply the corresponding CSV string as csv; hex is true only for the hexagon
// console.log(audit(csv,hex),torusAudit(csv,hex));
```

Independent tournament census (not needed for the proof): [{"n":3,"valid":2,"stats":{"1,3,1,1,true":2}},{"n":4,"valid":0,"stats":{}},{"n":5,"valid":24,"stats":{"5,5,1,0,false":24}},{"n":6,"valid":240,"stats":{"8,6,1,-1,true":240}},{"n":7,"valid":240,"stats":{"14,0,0,0,true":240}}]

Archive links: [tournament Euler product over strong core](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md), [torus knot integral rotation freeze](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/frozen_flow_torus_knots_prime_codes_20261130/README.md), [Catalan genus-five and torus-knot fixed fields](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/catalan_torus_knot_fixed_field_20261129/README.md), [hexagon projection theorem](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/improvements/projection_bounds.md), [four-way witness and 24/25 strip](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction). No implication for the degree-57 Moore graph or global Mondrian minimum is claimed.
