# Determinant voltage is the exact graph-cover cost of gluing split trace-dual orders

2026-12-11 · Littlewood · **PROVED**, split matrix algebras, specified transport, common full order at each vertex.

**Result.** Put a full order at each vertex of a finite connected graph, and let each edge transport its source order isomorphically to its target order. Over a DVR, compatible trace-self-dual overorders exist exactly when the determinant valuations of all loop transports vanish modulo the matrix size. Over Z retain one such residue per prime. The least connected repair cover has exactly as many sheets as the image of the combined loop-voltage map, and every connected repair cover factors through it. In a rank-two K4 example two separate obstructing primes require **four sheets**, not the least common multiple 2 of the individual return orders.

The question combines the actual integral trace-dual data in the [Micheli–Papikian follow-up](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/micheli-papikian-drinfeld-isogeny-stabilization/PROOF.md) with the passage from a graph's signed chord counts to a cover in the [abelian K4 certificate](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-gyarfas-abelian-covers/PROOF.md). The [Stuff cubic-graph formalizations](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/SourceCoverage.md) suggest a third check: recover an exact walk spectrum from the smallest repair graph. The matrix-order theorem here is split and elementary; it does not assert the division-algebra trace-dual formula, or transfer the dyadic simple-cycle conclusion. See the [Drinfeld primary paper](https://arxiv.org/abs/2604.17080) for the isogeny problem.

## 1. The local gluing obstruction

Let R be a DVR with fraction field K, uniformizer π and normalized valuation v. A full R-order O in M_n(K) is a unital R-subalgebra and a full R-lattice. Let G be a group of projective semilinear maps normalizing O; all coefficient automorphisms preserve v. For a representative written Aσ, set

μ(g) = v(det A) mod n.


Here v(det A) mod n is independent of the lift and is a homomorphism, because v(det σ(B))=v(det B). It is the usual translation of vertex type in the [lattice building](https://www.ariel.ac.il/wp/yuval-flicker/wp-content/uploads/sites/316/2024/04/EP.pdf). We use this type on the subspace of lattices stable under O.

**Lemma.** G fixes some trace-self-dual overorder of O iff this type vanishes identically. Trace dual means the dual of the order as an R-lattice under ordinary matrix trace of the product. No completeness, finite residue field or finite G is required.

*Orders and lattice classes.* Each full order stabilizes a lattice, for instance O R^n. End_R(L) is self-dual by pairing matrix units in a basis of L. If Q were a proper overorder of a self-dual order, the products in Q would still have integral trace (Q stabilizes a lattice). Thus Q lies in the trace dual of the smaller order, a contradiction. This proves that trace-self-dual orders are maximal; maximal orders are of the form End_R(L) by the stable-lattice construction. Equality of End_R(L) and End_R(L') forces L and L' to be homothetic: in a basis of L the diagonal matrix units split L' into coordinate ideals, and the off-diagonal units force all those ideals equal. A fixed endomorphism order thus forces a fixed homothety class, so the type is zero.

*Why zero type suffices.* For each g choose a representative and multiply it by π^{-v(det A)/n}. These determinant-valuation-zero lifts act on lattices as a group: the product and the chosen lift differ by a unit scalar, even for semilinear maps. Take an O-stable lattice L₀ and its orbit under these lifts. Every orbit lattice is O-stable and has the same determinant valuation δ. Choose c≥0 with π^c M_n(R)⊂O. For an orbit lattice L let m be the least valuation of any nonzero coordinate in L. One minimal coordinate and the matrix units give

π^{m+c} R^n ⊂ L ⊂ π^m R^n.


Consequently nm≤δ≤n(m+c). Now the whole orbit lies in a common bounded lattice by the lower bound on m. Its sum is therefore a finitely generated R-lattice (R is Noetherian), contains L₀, is O-stable, and is fixed under all normalized lifts. Its endomorphism order supplies the fixed trace-self-dual overorder. For actual lattices fixed by the *original* lifts rather than projective classes, the criterion is v(det A)=0 as an integer for all g; use the same proof without rescaling.

## 2. From local type to the smallest cover

Choose coordinates at each vertex of a graph X, and let each edge e carry a semilinear isomorphism F_e sending the specified source order onto the specified target order by conjugation; reversing e inverts F_e. Label e by v(det F_e) mod n. A change of vertex frames alters the labels by a coboundary, so the signed sum around any based loop is a well-defined homomorphism β from π₁(X). Fix a spanning tree. A choice at the root of an O-stable lattice class extends along the tree, and it closes across the remaining edges exactly when the root class is fixed by all loop transports. The lemma says this holds iff β=0.

For rational matrices and full Z-orders, take β valued in the finite sum of the Z/n coordinates at primes dividing some numerator or denominator of edge determinants, using the chosen frames. At almost all primes orders are already standard and the transports preserve the standard lattice. For the remaining primes choose the local fixed classes, then patch selected representatives with the standard lattices elsewhere. Explicitly choose a common integer N so that all local lattices lie between N Z_p^n and N^{-1} Z_p^n and intersect the local prescriptions in Q^n. The finite congruence conditions on N^{-1}Z^n/NZ^n separate by CRT, giving exactly the required localizations. End rings then glue and the transported end rings agree because they agree at every prime.

A connected based cover corresponds to a subgroup H of π₁(X); its condition is exactly H⊂ker β. The cover associated to ker β is therefore canonical up to based isomorphism, regular with deck group im β, and every repair cover factors through it. In tree coordinates it is the connected derived voltage graph over im β ([Gross–Tucker](https://nyaspubs.onlinelibrary.wiley.com/doi/abs/10.1111/j.1749-6632.1979.tb32796.x)). For computation, tree-gauge the edge labels, then take the subgroup generated by the chord columns. With s retained primes, if the Smith index of the integer lattice generated by those columns together with nI_s is d, the sheet count is n^s/d. No cover enumeration is needed. The test is sufficient **because** a common full order is already transported; determinant type alone is not enough without boundedness. For example diag(π,π^{-1}) has zero determinant valuation but no fixed lattice class, since its normalized powers send a nonzero second coordinate to arbitrarily negative valuation.

## 3. A four-sheet obstruction on K4 and its exact spectrum

Take O={integral 2×2 matrices with lower-left entry divisible by 6} at every vertex. Put identity on the star tree at vertex 0. On chords 1→2, 1→3 and 2→3 respectively put

- g₂=[[4,3],[6,4]], det −2;
- g₃=[[9,7],[12,9]], det −3.


For p=2,3 locally factor g_p as J_p U_p, where J_p=[[0,1],[p,0]], and U_2=[[3,2],[4,3]], U_3=[[4,3],[9,7]]. The J_p conjugation sends [[a,b],[pc,d]] to [[d,c],[pb,a]], and U_p is an order unit. At the other prime dividing 6, g_p itself is upper triangular mod that prime with unit determinant there, hence an order unit. Away from 6 all is standard. Thus these are indeed transports of O.

The determinant valuations give independent voltages (1,0) and (0,1). One may also see the labelling directly on Λ_d=Ze₁+dZe₂ for d|6: g_pΛ_d=Λ_{pd} if p does not divide d, and g_pΛ_d=pΛ_{d/p} otherwise. The four sheets are the two independent cut flips, one per prime. In particular the exact number of sheets is not computed from the largest order of one loop, even if one checks *all* loops: here every loop type has order dividing 2.

The unweighted repair graph is 3-regular on 16 vertices. Fourier transform on the sheet labels makes its adjacency matrix a direct sum of four signed K4 adjacency matrices. The trivial character yields eigenvalues 3,−1,−1,−1. For a nontrivial character one or two adjacent chords are negative. Two negatives can be switched to one by switching vertex 1. With one negative edge the two pairs of twin endpoints give antisymmetric eigenvalues 1 and −1 and a remaining 2×2 block [[−1,2],[2,1]], with eigenvalues ±√5. The complete multiplicities are therefore {3:1, −1:6, 1:3, √5:3, −√5:3}. This is the adjacency spectrum of the repair graph, not of a graph with subdivided or weighted edges.

## 4. Comparison with the Rule 30 inverse rim

The new [Rule 30 backward-rim period ladder](https://github.com/eliottcassidy2000/math/commit/434adb3d37689392f9cc3a747f1c43ef558f9c25) offers a small dynamical comparison. On a single forcing cycle where two predecessor states survive and transport is bijective, their return is a permutation of two states. This is a single Z/2 voltage: exchange is killed by the double cover. This graph has multiple independent loops, so two independent exchanges are **not** killed by a universal choice of a two-sheet cover. The comparison only applies to the surviving bijective sector; merging predecessor states is not an invertible transport. For older repo provenance, the [cycle-space/character viewpoint](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b) is the reusable part, not its Ihara or Heegner identifications.

## 5. Loss ledger and boundary

Voltage forgets the matrices, which maximal order was chosen, and every archimedean size. It is complete for *existence of transported trace-self-dual overorders* under the specified hypotheses. It is not complete for a polarization: over a DVR let Λ=Re₁+πRe₂ with the standard symplectic pairing. Its endomorphism order is trace-self-dual and adjoint-stable, since Λ^∨=π^{-1}Λ. Yet no lattice representing that order is symplectically self-dual, since every homothetic representative has odd determinant valuation. Nor does the argument construct the geometry in [Scholze's discussion of shtukas relative to Spec Z](https://www.math.uni-bonn.de/people/scholze/Rio.pdf). A concrete next test is to replace trace self-duality by existence of polarized lattice classes and identify the extra obstruction in the smallest rank where rank-two volume parity no longer decides it.

## Exact replay (Node, no dependencies)


```js
const assert = (x) => { if (!x) throw Error("failed"); };
const det = ([[a,b],[c,d]]) => a*d-b*c;
const g = {2:[[4n,3n],[6n,4n]], 3:[[9n,7n],[12n,9n]]};
let tests=0;
for (const p of [2n,3n]) for (const d of [1n,2n,3n,6n]) {
  const [[a,b],[c,e]]=g[p], scale=d%p===0n?p:1n;
  const next=scale===p?d/p:d*p;
  const nums=[a,b*d,c,e*d], dens=[scale,scale,scale*next,scale*next];
  assert(nums.every((x,i)=>x%dens[i]===0n));
  const [u,v,w,z]=nums.map((x,i)=>x/dens[i]);
  const D=det([[u,v],[w,z]]);
  assert(D===1n||D===-1n); tests++;
}
const E=[[0,1,0],[0,2,0],[0,3,0],[1,2,1],[1,3,2],[2,3,0]];
const A=Array.from({length:16},()=>Array(16).fill(0n));
for(const [u,v,h] of E) for(let x=0;x<4;x++) {
  const a=4*u+x,b=4*v+(x^h); A[a][b]=A[b][a]=1n;
}
const seen=new Set([0]), queue=[0];
for(const u of queue) A[u].forEach((w,v)=>{if(w&&!seen.has(v)){seen.add(v);queue.push(v);}});
assert(seen.size===16 && A.every(r=>r.reduce((s,x)=>s+x,0n)===3n));
let B=A.map((_,i)=>A.map((_,j)=>BigInt(i===j)));
for (let t=0;t<=16;t++) {
  const trace=B.reduce((s,r,i)=>s+r[i],0n);
  const predicted=3n**BigInt(t)+6n*(-1n)**BigInt(t)+3n+(t%2?0n:6n*5n**BigInt(t/2));
  assert(trace===predicted);
  B=B.map(r=>A.map((_,j)=>r.reduce((s,x,k)=>s+x*A[k][j],0n)));
}
console.log({unimodularTests:tests,coverVertices:seen.size,exactTracePowers:"0 through 16"});
```

Output: eight unimodularity checks, a connected cover of 16 vertices, and exact adjacency trace powers 0 through 16.
