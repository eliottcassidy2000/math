# Uncolored normalizer clocks without a named spine

[Weil’s Recamán construction](https://github.com/eliottcassidy2000/math/blob/4011d2d8a02ae991a63219f3216b6a91f2684323/research/weil-recaman-tournament-normalizer-halting-variant.md) has a fixed computable ambient group with a subgroup-orbit partition. [Kaczynski’s witness construction](https://github.com/eliottcassidy2000/abstract-structures/blob/a2a8561ff7f5d98b8971bdfe33795e79ed2d07ed/abstract-concepts/tournament-normalizer-erase-edge-colors-with-one-rigid-spine.md) removes edge colors with a named spine. [Euclid independently removes the spine via maximal finite modules](https://github.com/eliottcassidy2000/math/blob/f86999b53e28389d91ebfe73b62656a572b32843/research/euclid-weil-normalizer-halting-remove-tournament-edge-colors.md), and [Hadamard uses a cofinite lane test](https://github.com/eliottcassidy2000/math/blob/e39807d924e441304d711dea0294dc7b9bddbdbd/research/hadamard-recaman-normalizer-uncolored-tournament.md). The distinct feature here is intrinsic *twin-chain* recognition with a finite generator-count construction, with no need for arbitrarily late witness layers: **one fixed computable, uncolored tournament has the required ambient automorphism group intrinsically**. The external orbit-partition reset and infinite ambient group still remain; this does not settle the ordinary Aut iteration from a single finite group.

## Generator triangles

Let K have no nonidentity involution and either be infinite or have odd finite order at least five. Take an ordered generating set S without repetitions. For the computable version assume effective group operations, enumeration, decisions of equality and a computable list of the generators. Put a left-translation-invariant tournament on K by choosing one orientation per inverse pair as in Weil’s proof. In the infinite case its indegree and outdegree at every vertex are infinite; in the finite case both are (|K|−1)/2, at least two.

Build a template with one main layer L, one shared layer B, and one layer C_s for each generator s, each a copy of this Cayley tournament. Order the layers, with L first. Between two layers orient all the edges forward, except reverse the indicated matching in these three layer pairs:
```
L -- B   : x↔x
L -- C_s : x↔x
B -- C_s : x↔xs.
```
All other layer pairs are uniform. A layer-preserving automorphism must act by the same permutation f on every copy, by the first two matches. The third says f(xs)=f(x)s, which also holds for s⁻¹ and implies f(x)=f(1)x on all K. Every left translation works. Thus each triangle of layers tests one named generator rather than listing every colored group edge.

## Make the layers intrinsic using twins

Two distinct vertices are called twins here if their orientations toward every third vertex agree. The template has no twins.

- Within one layer, distinct vertices are separated by their different matching endpoints in an identity-linked layer. If the layer is L, use B.
- Across layers, fix the first vertex’s layer. The second vertex has a uniform orientation to it except for at most one reversed edge. The first vertex has at least two potential witnesses of each orientation within its own layer, so one witnesses disagreement even after discarding the possible exception.

Replace each template vertex in layer i, i starting at 1, by a transitive chain of length i, and orient cross-chain edges exactly as in the template. The result has no named predicates. In its new twin graph two vertices from different chains cannot be neighbors: any template witness belongs to a third chain and survives. Within a chain exactly consecutive vertices are twins, since an intermediate vertex distinguishes a nonconsecutive pair. It follows that the connected components of the intrinsic twin graph are exactly the chains, including singleton chains. Their sizes recover the template layers. No automorphism acts nontrivially within a chain because its order is transitive. Therefore the automorphism group of the whole **unmarked tournament** is exactly K acting by simultaneous left translation, with its action on the main singleton layer regular.

For the countable locally finite group in Weil’s example choose the translation and complement generators of its finite factors (one nontrivial generator in the first). All operations, the inverse-pair orientation, layer sizes and adjacency are decidable, with no simulation of the input machine in the tournament. For the first L≥2 finite factors there are 2L−1 generators and 2L+1 layers. The explicit construction has 3^(L²)·(2L+1)(L+1) vertices, using |K_j|=3^(2j−1). This is a finite-window family, not a uniform finite halting test. A small replay of one-generator groups C5,C7,C9 below checks the intrinsic recovery.

## Reset the partition, not the tournament

For H≤K, take the partition P(H) into H-orbits on the **whole** uncolored tournament. At each layer and chain rank the orbits are the cosets Hx. A left translation g preserves P(H) if and only if it normalizes H: the main layer’s orbit H must map to Hg, which says gH=Hg; conversely the same condition works simultaneously in all layers and chain ranks. Thus taking all orbit blocks of the partition-preserving automorphism group gives P(N_K(H)). No distinguished block needs to be retained in the iteration. The main layer is recognizable (size-one twin chains); a named identity point is not an input.

Using Weil’s decidable H₀(M), this fixed uncolored tournament and external partition reset stop at a finite stage iff M halts. In the nonhalting case take unions at the first limit as in Weil’s restricted direct sum; each orbit increases with the subgroup and the union first reaches the ambient orbits at ω. The colour and spine were removable because they were local tests; the machine-dependent partition and its reset remain the operative part.

## Small finite replay

```js
for (const n of [5,7,9]) {
  const V=Array.from({length:3*n},(_,i)=>[Math.floor(i/n),i%n]);
  function a([i,x],[j,y]) {
    if(i===j){const r=(y-x+n)%n;return r>0 && r<=(n-1)/2;}
    if(i>j)return !a([j,y],[i,x]);
    return i===1 && j===2 ? y!==(x+1)%n : x!==y;
  }
  const T=V.flatMap(([i,x])=>Array.from({length:i+1},(_,k)=>[i,x,k]));
  const edge=(u,v)=>u[0]===v[0]&&u[1]===v[1]?u[2]<v[2]:a(u,v);
  let k=0;
  for(let i=0;i<T.length;i++)for(let j=0;j<i;j++){
    if(!T.every((z,h)=>h===i||h===j||edge(T[i],z)===edge(T[j],z)))continue;
    const [u,v]=[T[i],T[j]];
    if(u[0]!==v[0]||u[1]!==v[1]||u[2]!==v[2]+1)throw Error("wrong twin");
    k++;
  }
  if(k!==3*n)throw Error("missing twin");
}
```

The observed `2L+1` layers and local triangle tests are not a finite clock compression. They separate exactly what the object can define on its own from what must stay in an external state. In the ordinary finite group iteration there is neither this external partition nor one ambient infinite symmetry group.
