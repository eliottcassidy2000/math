# The golden-geodesic reverse: when a named local comparison can choose a side

The spherical computer's cycle recursion has a sharp extension. For odd factors the barycentric reverse can be made **strictly compositional on chains**, so going through an intermediate mesh gives exactly the same map as reading back directly. For even factors the paper's order-five symmetry is **maximal in order** among rotation subgroups admitting this local reverse on the projective meshes, at every base frequency. This concerns local chain reverses, not unrestricted linear decoders on cycles.

## Carrier law, and why tournaments see it

For each fine vertex x, keep its minimal old simplex σ(x) and the stabilizer G_x acting on its coarse vertices. A local reverse at x must assign an invariant zero-chain in σ(x) of augmentation one. Over F₂ this exists exactly when the stabilizer has an odd-size orbit of coarse vertices. The invariant zero-chains are sums of whole orbits, and augmentation is their cardinality mod two. A *single vertex* choice is stronger: it requires a fixed coarse vertex. One odd orbit of size three does not satisfy that stronger demand.

This condition is sufficient for a chain reverse in all degrees, not just on vertices. On a simplex, oriented chains are the exterior powers of its free vertex module; the boundary is contraction by the augmentation. Extend the vertex maps with exterior powers, in the carrier of each fine simplex. Because the vertex maps preserve augmentation they commute with boundary, and the maps agree on shared faces. Composing with subdivision is the identity: in each dimension support is in the original simplex, the reverse fixes old vertices, and the top boundary on a positive-dimensional simplex is nonzero. Thus induction forces the original simplex back.

A tournament encodes the single-choice version of a two-candidate comparison. Swapping its endpoints would reverse its unique arc, so a two-cycle orbit is a genuine obstruction, not an arbitrary tie-break. On three candidates an invariant cyclic tournament *can* support a rotating orbit, though it cannot name one winner. The exterior-power reverse accepts its three-term parity sum. Equivalently, any automorphism of a finite tournament belongs to an odd-order group: a nonidentity involution swaps at least one pair and would reverse that pair's arc. This is the exact point where a tournament shadow can be too restrictive for a linear arithmetic comparison.

## Odd refinements compose on the nose

In an old simplex, write the fine vertex in integer barycentric coordinates (b_i) of sum k. If k is odd, read it as Σ (b_i mod 2) v_i. This read is supported in the minimal carrier, preserves augmentation, and is rotation equivariant. For a staged refinement by factors k and l, the direct barycentric numerator is the integer matrix product of the two named barycentric comparisons. Reduction mod 2 commutes with that product. So for odd k,l the direct and staged reverse coincide already on vertices, and exterior functoriality makes them coincide on every chain. The same argument works over any coefficient field when k is invertible, using b_i/k and the appropriate coefficient characteristic.

In Q_f, the subdivision chain map sends each of the 10f² old faces to the sum of its k² named descendants. With any local chain reverse, the cycle-detail kernel identifies equivariantly with
     
    ⊕_(old faces τ) F₂^(k²)/⟨all-ones face vector⟩.

Indeed subdivision is an isomorphism on H₁; a kernel cycle is therefore a fine boundary. The map from fine 2-chains to detail sends c to (1−iR)∂c. Its kernel is exactly the image of old 2-chains: if (1−iR)c is a fundamental class, it also lies in that image (subdivision sends the old fundamental class to the fine one), hence c does too. For odd k the constant vector in each face has odd augmentation, so the quotient is canonically the even-parity face subspace. This recovers the stated 10f²(k²−1) independent detail bits and preserves the sheet-change class. At even k the constant vector has even parity, so that particular identification no longer works.

## Even refinement: at every projective base frequency, order five is optimal

In standard icosahedral coordinates put φ=(1+√5)/2. One parent face has corners (1,φ,0), (−1,φ,0), (0,1,φ). Reflection in the plane x=0 swaps its first two corners and fixes the third. On the antipodal quotient, that reflection is the same map as its negative, a 180-degree rotation. At **every** old frequency f the barycentric grid has an edge joining (1,0,f−1)/f and (0,1,f−1)/f in this face. The half-turn swaps the ends in the quotient. For even k its midpoint is a fine vertex fixed by the half-turn. The only orbit on its two possible old endpoints has size two, so no equivariant local reverse exists even allowing linear combinations. All icosahedral half-turns are conjugate. Any even-order subgroup contains an involution and therefore fails.

Conversely any odd-order subgroup admits the linear reverse by the orbit criterion (or by averaging). An order-five subgroup is stronger: its stabilizers cannot permute the two or three vertices of a simplex nontrivially, so an equivariant single-corner reverse can be chosen by orbit representatives, with **no** averaging, at every factor. The only possible odd subgroup orders in the 60-element rotation group are 1,3,5,15. A group of order 15 is cyclic by the Sylow counts, and no icosahedral rotation has order 15. Therefore order five is the maximum and the symmetry index 12 is sharp. This explains why the 120→240→480 schedule can retain *all* the symmetry that the even-factor local problem permits. It does not say that a nonlocal linear reverse also fails.

## Archive concordance: what to carry forward

- **March — [uniform hypergraph Burnside](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/04-computation/k_uniform_hypergraph_enum.py)**: count fixed subsets as unions of whole orbits. Here the orbit count has a new use: an odd orbit is exactly what makes the invariant selector possible.
- **April — [cyclic-triple obstruction](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md)**: the directed triangle forbids a transitive face. Here a rotating triangle has no invariant winner but still has an invariant sum, separating a winning mark from a supported face.
- **May — [natural-operation shadows](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-362-natural-operation-graph-shadows.md)** and the [labelled incidence core](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/hypotheses/HYP-1900-lrc-tournament-incidence-core.md): the additive pair-shadow becomes a transitive tournament, but the operation's second input disappears. On the mesh one must keep the entire carrier alongside its boundary pair.
- **June — [uniform enumeration challenge](https://github.com/eliottcassidy2000/math/blob/2476ce4fbe27a5d5ff644c860ba11a48734f881d/03-artifacts/hypergraph-enumeration-challenge.tex)**: enumeration tells which supports exist; it is not the coefficient or restriction map needed for a decoder.
- **July — [canonical blocker-word handoff](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md)**: retain a two-owner fork rather than assign one endpoint by an arbitrary gauge. The even midpoint is precisely a fork whose two owners are exchanged by symmetry.
- **August — [three-face availability](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-3286-three-face-availability-helly-defect-and-binary-origin-width.md)**: pairwise availability misses a triple obstruction, and a marked origin repairs the finite comparison. Here keeping actual barycentric numerators makes composite carries identifiable instead of guessing from pairwise matches.
- **September — [residual support compression](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-4309-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md)**: keeping a named support family is what lets a discarded layer be checked. Here the face-detail kernel is an explicit support family, with a one-dimensional relation in each physical face rather than one anonymous total.
- **October — [tournament cyclic-triple realization fibres](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md)**: an exact hypergraph can retain structure while forgetting orientations that must be supplied separately. Here the midpoint needs a transport or a deliberate symmetry reduction, not a second count of overlapping pairs.
- **December — [marked Pasch trade](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md)** and [palette monodromy](https://github.com/eliottcassidy2000/math/blob/7217541a56fcb78273df08fed8402dcefca7f844/research/golden-geodesic-recursive-palette-monodromy.md): one measures a failure of a named operator to descend despite identical pair Gram; the other records three-position transport. Neither is the binary memory itself. The odd chain reverse above supplies the missing precise composition law for this mesoscopic model.

```js
function comp(n){const L=[];for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)L.push([a,b,n-a-b]);return L;}
const mod=v=>v.map(x=>x&1), sum=(A,c)=>[0,1,2].map(j=>A.reduce((a,v,i)=>a+c[i]*v[j],0));
let tests=0;
for(const k of [1,3,5,7])for(const l of [1,3,5,7])for(const c of comp(l)){
 const A=comp(k);
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++)for(const h of [0,A.length-1]){
  const B=[A[i],A[j],A[h]];
  if(String(mod(sum(B,c)))!==String(mod(sum(B.map(mod),mod(c)))))throw Error("composition");
  tests++;
 }}
for(let f=1;f<=50;f++)for(let k=1;k<=20;k++){
 const u=[1,0,f-1],v=[0,1,f-1];const a=u.map((x,i)=>k*(x+v[i]));
 if(a.every(x=>x%2===0)!==(k%2===0))throw Error("midpoint");
 tests++;
}
console.log(tests);
```

The replay checks 135,120 barycentric composition and midpoint tests. The symmetry and chain arguments above prove the statements at all scales.
