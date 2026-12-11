# The ternary norm complex separates torus area from spherical obstructions

December 11, 2026. Consequences of [Neményi's based torus-block decomposition](https://github.com/eliottcassidy2000/math/commit/65ebeadfc5f49f975fa7513c8f1c17daf2b3774e), using the 820-vertex clique complex X. These are topological statements about that finite complex, not identifications with analytic shtuka cohomology.

The second homology has rank 1,644. There are two different ways it matters:

* The cup-product image of H¹⊗H¹ has rank **6** and canonically detects the two torus sectors. The remaining 1,638 dimensions in H₂ are precisely the image of spherical homology classes.
* The second homotopy group, as a module over R=Z[π₁X], is free of rank **1,640**. That is the minimum number of three-cells needed to make X aspherical, without changing its two-skeleton. Two of these spherical generators vanish in ordinary H₂, but cannot be dropped.

## 1. Intrinsic torus sectors from cup rank

Use the wedge description: two standard T³ two-skeleta, 1,434 circles, and 1,638 spheres. On either torus skeleton, the inclusion into T³ induces isomorphisms in H¹ and H²: the one ordinary three-cell has zero cellular boundary. Naturality then makes the degree-one product the exterior product into ∧² of the rank-three lattice. All products between different summands vanish. The spheres supply 1,638 independent classes on which every such product vanishes; the circles supply the cup radical of rank 1,434 in H¹.

Over any field k, divide H¹(X;k) by its cup radical. For a class u there, the rank of v↦u∪v is 0 at zero, 2 if exactly one torus component of u is nonzero, and 4 otherwise. Hence the set of elements of rank at most 2 is **exactly the union of the two torus three-spaces**. They are the maximal linear spaces contained in that locus, even in characteristic two: a subspace containing nonzero vectors from both sides contains their sum of rank 4. Thus the two torus spaces are recovered up to interchanging them, without chosen ports or a given wedge decomposition. The same rank test over Q recovers the integral rank-three sublattices by saturation modulo the radical. Over a field of size q the rank counts in the six-dimensional quotient are 1, 2(q³−1), (q³−1)² at ranks 0,2,4, respectively.

## 2. Equivariant sphere counts and an exact completion

The universal cover of the standard torus two-skeleton is the two-skeleton of the cubical tiling of R³. Since the full cubical complex is contractible and three-dimensional, its third boundary is injective and its image is the kernel of its second boundary. Thus by degree-two Hurewicz the spherical module has one free group-ring generator: the boundary of a single cube, with all its deck translates. The underlying ordinary boundary vanishes, but the six faces in the universal cover are not identified in opposite pairs; they carry distinct translation coefficients.

For a wedge, the universal cover is a tree of copies of the lifted summands joined at points. Its H₂ is the direct sum of the H₂ of those copies. Inducing each free torus module to π₁X gives one copy of R; the 1,638 sphere factors give one copy each; the circles give none. Therefore π₂(X)=R^(2+1638). Under projection to ordinary H₂ only the 1,638 sphere generators survive, and they land exactly in the homological annihilator of cup products. The two extra generators are the translated boundaries of torus cubes. Equivalently, after coinvariants the kernel of the spherical-to-ordinary map has rank two, and the quotient of H₂ by spherical classes has rank six.

Attach the two torus cubes and a three-cell along each wedge sphere. The result is homotopy equivalent to T³∨T³∨(1,434 circles), which is aspherical by the same tree-of-spaces construction with contractible universal covers. The original marked model realizes the same completion by filling 820 cubes in each block. Fewer three-cells could not kill π₂: the attached spheres must generate the original spherical module over R, and its augmentation quotient has rank 1,640 over Z. After this completion b₁ remains 1,440, b₂ falls to 6, and b₃ is 2. So reading only the change in b₂ undercounts the necessary three-cell attachments by two.

This gives a concrete local/global separation. One can classify ordinary seam charges via cup products, but to fill the complex one must retain the marked cube boundaries rather than just their ordinary homology.

## Small cup-rank replay

The code tests every class after quotienting by the radical over F₂, F₃ and F₅. The integral homotopy calculation is the argument above, not a numerical inference.

```js
function probe(q){
 const counts={};
 const V=Array.from({length:q**6},(_,i)=>Array.from({length:6},(_,j)=>(i/q**j|0)%q));
 function rank(M){
  let r=0;
  for(let j=0;j<6;j++){
   const k=M.findIndex((v,i)=>i>=r&&v[j]%q);if(k<0)continue;
   [M[k],M[r]]=[M[r],M[k]];
   let inv=1;while(M[r][j]*inv%q!==1)inv++;
   for(let i=r+1;i<6;i++){
    const a=M[i][j]*inv%q;for(let h=j;h<6;h++)M[i][h]=(M[i][h]-a*M[r][h]+q*q)%q;
   }
   r++;
  }
  return r;
 }
 for(const u of V){
  const M=[[0,1],[0,2],[1,2],[3,4],[3,5],[4,5]].map(([a,b])=>Array.from({length:6},(_,j)=>j===a?(q-u[b])%q:j===b?u[a]:0));
  const r=rank(M);counts[r]=(counts[r]??0)+1;
 }
 if(counts[0]!==1||counts[2]!==2*(q**3-1)||counts[4]!==(q**3-1)**2)throw Error([q,counts]);
 return counts;
}
for(const q of [2,3,5])probe(q);
```
