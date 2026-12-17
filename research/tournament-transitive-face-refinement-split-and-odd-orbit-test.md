# Tournament refinement preserves the old cycle register, with a different symmetry gate

The [Golden Geodesic refinement calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md) splits old circulation from fine face-boundary detail, with a separate sheet-change test. There is an exact tournament counterpart, but the obstruction belongs to a *stabilizer acting on a fiber*, not to an even refinement size by itself.

## The exact binary recursion

For a tournament T on n≥2 vertices, replace vertex i by any nonempty tournament B_i. Keep every cross-fiber orientation equal to the coarse arc. Call this lexicographic blow-up U. Let X(T) be the simplicial complex of transitive vertex subsets. Equivalently its minimal nonfaces are the cyclic triples. This is not GLMY path homology.

Collapse each B_i to i. This is a simplicial map on transitive faces, and its chain map P sends a simplex with repeated fiber to zero once the dimension drops. A choice of one representative in each fiber gives a section S on simplicial chains. In particular on the complete underlying graphs,

    Z1(K_|U|; F2) = S Z1(K_n; F2) ⊕ ker(P|Z1).

For equal fiber sizes k, the detail dimension is C(kn−1,2)−C(n−1,2); in general replace kn by Σ|B_i|. Every detail cycle is a sum of boundaries of transitive triangles supported in at most **two** coarse fibers. To see locality, for an edge xy joining different fibers, route through their representatives a,b: the four-edge correction x–y–b–a–x is the sum of the two transitive triangles xyb and xba (degenerate terms disappear). For an edge internal to a fiber, its correction through that fiber's representative is a triangle boundary as an abstract edge chain; if the triangle is cyclic, cone its three edges to a vertex in *another* fiber. All three mixed triangles are transitive. On summing the corrections over a cycle, the representative stems at each endpoint cancel in pairs. Consequently P induces an **isomorphism on H1 of the transitive-face complexes**, not just a surjection. This is the counterpart of the unchanged coarse memory: no new H1 survives, while the raw edge-state space grows.

## The sharp symmetry condition

The collapse P is already equivariant. The potentially obstructed map is its local right inverse S (opposite arrow convention to starting with a geometric subdivision map). Let a group G act on refined and coarse face complexes compatibly with the fiber labels. Over F_p an equivariant section supported in the correct coarse fibers exists **iff**, for each orbit of coarse vertices, the stabilizer of one representative has a fiber orbit of length prime to p. Necessity is visible at degree zero: S(i) must be invariant and have augmentation one, whereas on an orbit of length divisible by p all invariant chains have augmentation zero. Sufficiency: give such an orbit total coefficient one, transport this chosen 0-chain equivariantly across the orbit of coarse vertices, and lift each coarse simplex by multiplying the 0-chains on its vertices and expanding into fine faces. Because each factor has augmentation one, removing a vertex commutes with the boundary. The same choice works in every dimension.

* Over F2 an **honest tournament automorphism group has odd order**: an involution would swap a pair and thereby reverse its arc. Therefore for genuine automorphisms all stabilizer orbits are odd, and *every* blow-up size, even or odd, admits an equivariant section.
* If the action is allowed to reverse all arcs, an involution is possible. On a transitive fiber reflected by order reversal, the middle vertex gives a section for odd k. At even k every orbit is a reflected pair, so no local equivariant section exists. A one-vertex coarse tournament refined to a transitive k-tournament is already a sharp model of the swapped-seam obstruction. Restriction to a fivefold subgroup removes this binary obstruction, by the same odd-group averaging as on the sphere.
* The integral arithmetic analogue is coefficient-sensitive. Over Z the fiber orbit sizes must generate the unit ideal (gcd one), and over F_p only one size needs to be nonzero mod p. A rotating directed 3-cycle works in characteristic two but fails in characteristic three. Thus symmetry data that can be erased in a binary register can matter in a marked arithmetic comparison.

## Where the new higher-dimensional topology lives

The actual face collection is a polyhedral join: a choice of transitive faces in fibers is admissible exactly when its nonempty support is a face of X(T). This is a special case of the general [polyhedral-join framework](https://intlpress.com/site/pub/files/_fulltext/journals/hha/2018/0020/0002/HHA-2018-0020-0002-a013.pdf), not a new general join operation. Let L_i be the reduced chain complex of X(B_i), truncated so degree zero is the kernel of augmentation. Grade all augmented chains temporarily by number of vertices, so the empty face has degree zero. In each fiber split off the two-term chain with the empty face and an augmentation-one representative. Expand the tensor product. The summand using L_i at exactly the named indices J is zero unless J is a coarse face; if it is a face, the remaining factors range exactly over the link of J. This yields a chain direct sum

    C_aug(X(U)) ≅ ⊕_{J∈X(T)} (⊗_{i∈J} L_i) ⊗ C_aug(link_X(T) J)

in the vertex-count grading (each L_i likewise shifted from ordinary degree by one). Boundary stays inside a summand; the empty-J term is precisely the old state. Over fields this gives the corresponding reduced Betti numbers by Künneth, retaining the name of every support J.

Every X(B_i) is connected. Thus new H2 can only come from a single marked fiber with H1 and a coarse vertex with disconnected link. In a tournament the link of i has two cliques on its incoming and outgoing neighbors, and it disconnects exactly when both sides are nonempty and every edge between them goes from the outgoing side to the incoming side. For example, blow up the directed 3-cycle by a directed 3-cycle at each vertex: the nine-vertex result has reduced Betti polynomial **t+3t²+3t³**. Repeated ternary blow-up has the exact recursion P_(j+1)=t(1+3P_j+3P_j²) starting at P_1=t. In contrast, using transitive fibers adds raw cycle details but no new homology in any degree. This is why a tournament fiber replacement need not behave like a subdivision in higher degree.

A converse bit is also separate from the cycles above: X(T) is the same for T and its full reversal. The October modular-tree result describes exactly which prime-node converse bits are hidden by the cyclic-triple deck. For a known prime quotient up to converse, one marked coarse arc disambiguates the bit; any cross-fiber copy of that arc reads it exactly. No calculation on the unsigned face complex alone recovers that bit.

## Archive integration: named sources and what each contributes

| Session | Inherited mechanism or caution used here |
|---|---|
| [Mar 5, S3: odd-cycle packing](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469) | Cycle supports become typed packing objects; they are not the same as the filled transitive faces. |
| [Mar 8, S48: uniform hypergraph enumerator](https://github.com/eliottcassidy2000/math/commit/dc29df04e3e5993ca0493e041e1c65d89a67c530) and [connected uniform counts](https://github.com/eliottcassidy2000/math/commit/b7d648bc10d6f4d5172a15f033797a18747524fc) | Orbit counts and connected-component extraction motivate keeping a uniform obstruction deck separate from its face complex. |
| [Mar 8, S41: simplex deformation](https://github.com/eliottcassidy2000/math/commit/b06757a15c4adbd5f763f0c93e4101307af89cd6) and [Mar 9, S44: simplex filling](https://github.com/eliottcassidy2000/math/commit/9b3f3aea5af01d8e802b50ac3249aa36b4791024) | Filled faces and allowed paths answer different questions; the present calculation explicitly uses transitive faces. |
| [May 29, S95: endpoint collision](https://github.com/eliottcassidy2000/math/blob/0bef8c6c6ebeb96d57cea6cc6145baa3b8aa87ca/01-canon/theorems/THM-356-endpoint-transfer-witness-criterion.md) | A private child witness is stronger than a rank calculation; the augmentation-one orbit is the actual named witness here. |
| [Jun 3, S574: obligation hypergraph](https://github.com/eliottcassidy2000/math/blob/70e7729f4082c794a282d2169e4a73c8bcee1c48/07-reflections/lrc-obligation-hypergraph-private-pivots-s574.md) and [Jul 25: blocker-word handoffs](https://github.com/eliottcassidy2000/math/blob/76e9c47616dd672f4428e1718d716ffa779cad0e/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md) | A quotient needs a witness/transition map; equal support alone does not carry the proof. |
| [Aug 27: response hypergraph](https://github.com/eliottcassidy2000/math/commit/b374f1e6bb85525fd077dd59488461d6ab429919) and [Sep 1: pair-tagged residual compression](https://github.com/eliottcassidy2000/math/blob/f9d08f0980049bf06e1072c6ad3ccee5a5265197/01-canon/theorems/THM-4307-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md) | Compression changes what can be recovered; keeping the lifted coarse summand and the marked detail separately avoids claiming a stronger unmarked equivalence. |
| [Oct 22: 3-adic Sierpiński tournament](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739) and [Oct 26: cyclic-deck modular tree](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) | The earlier ternary tower tracks Hamiltonian paths; the new recursion tracks reduced homology. The modular tree identifies the hidden converse tags. |
| [Nov 13, S309: moving core](https://github.com/eliottcassidy2000/math/blob/0360192113ba3d05ef04d95b909136797177fad3/05-knowledge/results/session309_changing_module_returns_20261113/HYPERGRAPH_SEAMS.md) | Matching and hitting-set witnesses yield distinct information about cyclic triples; we retain a different extra witness, the named coarse arc. |
| [Dec 11: two icosahedral polarities](https://github.com/eliottcassidy2000/math/blob/948680e99408d03fb6995101a57c0afaf85729a0/05-knowledge/results/hadamard_pollock_icosahedral_two_polarities_genus_nine_20261211.md) | Sheet and antipodal-end marks can be independent; do not equate the tournament's converse bit with the sphere's geometric sheet without a marked transport map. |

The recursion supplies an explicit graded `lift / fresh detail / recover` dictionary and its symmetry boundary, not arithmetic Frobenius descent or a construction of an absolute shtuka.

## Exact finite replay

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const cyc=[[0,1,0],[0,0,1],[1,0,0]];
const lin=k=>Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>+(i<j)));
function expand(A,children){
 const v=children.flatMap((B,i)=>B.map((_,j)=>[i,j]));
 return v.map(([i,j])=>v.map(([u,w])=>i===u?children[i][j][w]:A[i][u]));
}
function faces(A){
 const n=A.length,bad=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])bad.push((1<<i)|(1<<j)|(1<<k));
 const fs=Array.from({length:n+1},()=>[]);
 for(let s=0;s<1<<n;s++)if(!bad.some(m=>(s&m)===m))fs[pc(s)].push(s);return fs;
}
function betti(A){
 const fs=faces(A),r=fs.map(()=>0);
 for(let k=1;k<fs.length;k++){
  const ids=new Map(fs[k-1].map((f,i)=>[f,i])), b=new Map();
  for(const u of fs[k]){
   let z=0n;for(let s=u;s;s&=s-1)z^=1n<<BigInt(ids.get(u^(s&-s)));
   while(z){const i=z&-z;if(b.has(i))z^=b.get(i);else{b.set(i,z);break;}}
  }r[k]=b.size;
 }return fs.slice(1).map((a,k)=>a.length-r[k+1]-(r[k+2]??0));
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq(betti(expand(cyc,[cyc,cyc,cyc])).slice(0,4),[0,1,3,3]))throw Error('cyc');
if(!eq(betti(expand(cyc,[lin(2),lin(2),lin(2)])).slice(0,4),[0,1,0,0]))throw Error('transitive');
let seed=91,c=0;
function random(n){const a=lin(n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){seed=(Math.imul(seed,1664525)+1013904223)>>>0;a[i][j]=seed>>>31;a[j][i]=a[i][j]^1;}return a;}
for(let iter=0;iter<240;iter++){
 const m=2+iter%3,A=random(m),B=Array.from({length:m},(_,i)=>random((i+2*iter)%3+1));
 const h=betti(A), b=betti(expand(A,B));
 let extra=0;
 for(let v=0;v<m;v++){
  const I=[],O=[];
  for(let i=0;i<m;i++)if(i!==v)(A[v][i]?O:I).push(i);
  if(I.length&&O.length&&O.every(o=>I.every(i=>A[o][i])))extra+=betti(B[v])[1]??0;
 }
 if(b[1]!==h[1]||(b[2]??0)!==(h[2]??0)+extra)throw Error([m,b,h,extra]);c++;
}
if(c!==240)throw Error(c); console.log(c);
```

## Whole-cycle symmetry survives even when no marked vertex can lift

The converse obstruction in degree zero does **not** obstruct the graph cycle register. In fact the projection on binary graph cycles has a linear section equivariant under the **entire group of marked automorphisms and anti-automorphisms**, at every blow-up size. This extends the individual invariant lifts noted in the even doubled triangle to arbitrary tournaments and all binary cycles.

First take an anti-automorphism involution g. It fixes at most one coarse vertex, since two fixed vertices would force the arc between them to reverse without moving. For all 2-orbits of coarse vertices choose fiber representatives equivariantly. If there is a fixed coarse vertex v and a fixed refined point above it, also use that point. The ordinary representative lift then works.

Otherwise choose one swapped pair a,b above v. For every 2-orbit {i,gi} of other coarse vertices, lift the edge vi to the edge from a to the chosen representative above i and v(gi) to the edge from b to its partner above gi, choosing either naming within the orbit once. Edges away from v lift by representatives. This edge lift is equivariant, and the lift of a binary cycle has even degree everywhere except possibly at a,b. Their parities are equal because the degree of the coarse cycle at v is even. Add the edge ab precisely when those common parities are odd. The correction is linear and equivariant, and ab collapses to zero. Thus the output is a true cycle, maps to its exact original, and uses only its marked coarse fibers.

For the full group, the orientation-preserving subgroup H is normal of odd order. If there is no reversing element, average an arbitrary cycle section over H. Otherwise Cauchy's theorem gives an involution, necessarily reversing. Start with the section for this g and average its conjugates over H. Reduction of each conjugated section is the identity and |H| is odd; the average is still a section. Conjugation by g permutes the summands, so this section commutes with both H and g and hence with the full group. The cycle correction does not define a vertex-chain lift when no invariant augmentation-one 0-chain exists. This distinction is exactly why the geometric midpoint obstruction cannot be transferred wholesale to the tournament's coarse cycle register.
