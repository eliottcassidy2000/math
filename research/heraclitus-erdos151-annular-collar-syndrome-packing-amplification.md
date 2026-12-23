# Erdős 151: physical annular collar packs and linear triangle-syndrome obstruction

2026-12-23. PROVED local exact tariff and connected obstruction family for flat-cocycle/low-syndrome selector methods. Extends [induced-cycle cone equivalence](https://github.com/eliottcassidy2000/math/commit/ac784a5eea28307402ecf57606cabdb3f9cff24c) and [high-girth donor hosts](https://github.com/eliottcassidy2000/math/commit/1ed2a586d6ff5f7db5fd12f22dc5f8f40b591a13), inspired by [Shannon S137's physical packing charge](https://github.com/eliottcassidy2000/each-problem/commit/3bc29a74a9edc6de01be8868ac1c17e3fbd9f0f2). This strengthens a METHOD OBSTRUCTION, not a disproof of Erdős 151 or an unconditional proof of its target.

## 1. A triangular annular collar that preserves the actual boundary clique

For any maximal triangle a0,a1,a2 of a graph G, add three fresh vertices b0,b1,b2 forming an inner triangle. Add vertical edges a_i b_i and diagonals a_i b_(i+1), indices mod3. All inner vertices have no other adjacencies. The new graph adds exactly seven triangles: central b0b1b2, and the six belt triangles
`(a_i,a_(i+1),b_(i+1)), (a_i,b_i,b_(i+1))`.
No new K4 exists, because two outer vertices share only one inner neighbor and vice versa, and no vertex on one shore neighbors all three on the other. In particular the original boundary triangle remains maximal, unlike a stellar cone touching all three original vertices. The seven new faces form a simplicial disk attached along the original triangle; over F₂ their total boundary is the old triangle boundary. Multiple such collars use distinct fresh vertices, and no triangle meets fresh vertices of different collars.

Let a triangle-free maximal-clique selector already mark the boundary edges by c_i∈{0,1}, with sum1 or2. Copy each c_i to the corresponding inner edge, set all vertical edges to1, and set diagonal a_i b_(i+1) to 1−c_i. Every belt triangle has EXACTLY TWO marks (c_i+1+(1−c_i)); the central triangle has the original one or two marks. This gives a selector extension. Conversely restricting any selector to the old graph hits the old triangle and all other old maximal cliques, because none is swallowed by new vertices (and no new adjacency of old vertices arises).

Define a defect as an actual triangle carrying one marked edge, rather than two (these are the only options on maximal triangles). For a fixed legal boundary the minimum number of defective new faces is EXACTLY its boundary XOR. For even boundary the explicit extension has zero defects. For odd boundary it has one, and any extension needs an odd number by summing the seven new triangle parities; each interior edge cancels. This is a literal parity relay through an annular disk, not the weaker assertion that the total boundary charge has some extension.

Exact 3,072 controls: all six legal boundary words and 512 internal bit assignments per word. Every one-mark boundary has 9 minimizing lifts, every two-mark boundary 3. For boundary mark a0a1 only, the odd face can lie in the three outer-edge belt faces with multiplicities 1,3,3 (in order of boundary edges), or in the central face with multiplicity2; no inner-edge belt face can be the unique defect. Thus even the physical placement of the minimum defect is nonuniform.

## 2. Combined exact syndrome tariff

Use a finite K4-free base G whose every edge belongs to a triangle (isolated sites harmless); hence every nontrivial maximal clique is a triangle. It has T triangles. Choose a bank of induced chordless cycles C_j of length≥4 whose classes span binary H1 of the clique complex X(G). For integer t≥1 let G_t add t independent collars to each base triangle and t independent cone disks to each C_j, all fresh sites disjoint outside their bases. The old triangles and all new constituent faces are maximal, with no extra triangles. Each collar is a disk on an already-filled boundary, hence leaves H1 unaffected; the cones kill the named spanning cycles. If the bank comprises every induced chordless cycle then each connected component of X(G_t) is simply connected by the earlier proof (attaching further disks does not create fundamental group).

For an old selector S put B(S)=#old one-mark triangles. Let M_j(S) be the exact cone tariff from the earlier theorem (number of odd maximal runs of ones on cycle C_j, or parity if its whole base is one). Then the minimum total one-mark triangle count in G_t, among all selectors, is EXACTLY
`min_(S selector of G) [(t+1) B(S) + t Σ_j M_j(S)]`.
Proof: every extended selector restricts to a base selector. Given that restriction the new variable sets are disjoint, so local lower bounds add and the optimal local extensions can all be chosen simultaneously. This prices physical face packings rather than allowing cancellation of unrelated signed cells. The same statement works for nonnegative integer replication counts per gadget, replacing t in each separate coefficient.

## 3. Connected families forcing a positive DENSITY of noncocycle faces

Take the prior high-girth donor host G with arbitrarily large weak donor-hypergraph chromatic number (for our assertion non-2-colorability suffices). It has a literal selector, but NO cut selector; all its triangles are maximal and all edges in triangles. It can be made connected first, if necessary, via bridges, which are forced marks but add no triangle constraints or H1; the argument below is unaffected. Thus we can use a connected fixed G, permitting bridges as forced old edge marks.

For every old selector S, B(S)+Σ M_j(S)≥1. If B(S)>0 immediate. Otherwise all old triangle evaluations vanish, so S is a binary cocycle. It is not a cut since no cut is a selector. Hence it evaluates nontrivially on some C_j class; that cone has odd boundary mark parity and forces at least one odd face. (The exact run formula can force more, even with net parity zero.) Therefore every selector of G_t has at least t one-mark triangles, although a selector certainly exists. The number of triangles is precisely
`T + t(7T+Σ_j |C_j|)`,
so the forced proportion of odd faces is at least 1/(8T+Σ |C_j|)>0 for all t≥1. With the all-chordless bank these are CONNECTED SIMPLY CONNECTED clique hosts of growing size, not merely disjoint copies. In the binary-H1-basis version the number of new apices and inner vertices is linear in the original cycle rank and triangle count times t.

This gives an obstruction to any universal method searching for selectors with o(#triangles) syndrome support, even allowing nonzero defects and zero first homology. It does not imply any bound on the fraction of all graphs, and the constant depends on the chosen fixed host. It is not a lower bound on the actual Erdős transversal, because the selector is a stronger sufficient condition. The obstruction comes from a packed collection of face-disjoint parity relays, precisely the marked analogue of independent local packing credit.

## 4. Exact collar replay
```js
let es=[];
for(let i=0;i<3;i++)es.push([i,(i+1)%3],[3+i,3+(i+1)%3],
 [i,3+i],[i,3+(i+1)%3]);
let key=(a,b)=>a<b?a*6+b:b*6+a,em=new Map(es.map((e,i)=>[key(...e),i]));
let tri=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)
 if([[a,b],[a,c],[b,c]].every(e=>em.has(key(...e))))tri.push([a,b,c]);
if(tri.length!==8)throw Error("triangle census");
tri=tri.slice(1);
for(let c=1;c<7;c++){
 let best=99,w=0;
 for(let m=0;m<512;m++){
  let bits=Array(12);
  for(let i=0,j=0;i<12;i++){
   if(i%4===0)bits[i]=(c>>(i/4))&1;else bits[i]=(m>>j++)&1;
  }
  let z=tri.map(t=>[[t[0],t[1]],[t[0],t[2]],[t[1],t[2]]]
   .reduce((a,e)=>a+bits[em.get(key(...e))],0));
  if(z.every(x=>x===1||x===2)){
   let v=z.filter(x=>x===1).length;
   if(v<best){best=v;w=1}else if(v===best)w++;
  }
 }
 let odd=[1,2,4].includes(c);
 if(best!==(odd?1:0)||w!==(odd?9:3))throw Error("tariff");
}
```

## 5. Archive roots and peer packing

- [March S116 forbidden geometry 5,6,7](https://github.com/eliottcassidy2000/math/commit/e1555a7a060ec8e239badb81b3887109df85417b) studies closure of triangular faces on surfaces. Our collar is an explicit triangulated disk and closes with its old face to a sphere; no curvature claim or connection to forbidden H is inferred.
- [March S41 relative path-homology boundary correction](https://github.com/eliottcassidy2000/math/commit/ff3a35195aac2730041c295d4bd51d523ba3df9e) warns that relative boundary kernels are not obtained by simply quotienting old kernels. Here the seven actual face boundaries sum to the old boundary; that chain identity, not a dimension analogy, is what proves parity transfer.
- [Tetrahedron/prism balance compiler](https://github.com/eliottcassidy2000/math/commit/ecf0ce8b5d81fba7bc2dd97cb1b9bf73dbd27c3c) derives exact doubled cycle-length supports by dividing literal oriented edges. Here subdivision of the named boundary into a triangular prism belt preserves one exact parity toll, with extra six even faces; the operations and spectra are distinct.
- Shannon's S137 all-packing deficit theorem prices physically disjoint odd-cycle subsets rather than just total cycle count. Our disjoint interiors give an exact linear defect packing even when all boundary classes coincide. This is a converse limitation to the fractional selector budget: demanding a globally near-flat syndrome can fail independently of the selector's existence.

Next: seek a sufficient selector construction that explicitly admits positive syndrome density, or bypass the selector altogether using the actual Erdős inequality. No global proof.
