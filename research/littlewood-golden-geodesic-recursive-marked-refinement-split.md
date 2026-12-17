# Recursive geodesic memory: odd refinement is canonical, even refinement needs a mark

Griff Gurwell's *The Golden Geodesic as a Spherical Computer* (Dec. 11 revision, §§2, 6–7; [public record](https://zenodo.org/records/25308357)) separates its Petersen bridge code from the full binary circulation code on the antipodal quotient Q_f of the class-I icosahedral grid. Its midpoint route sends the chosen feedback pentagon to an odd 300-edge write at f=120. The recursion below is a different operation: it splits all the fine circulation states into a coarse state and individually named refinement modes. It uses only the nested barycentric subdivision of the model, not a hardware, fault-injection, or privacy claim.

## Canonical odd-step retract

Let I be the subdivision map on simplicial chains from Q_f to Q_fk. On coarse vertices it is the identity; it maps an edge or face to the sum of its subdivided edges or faces. Work over R=Z[1/k] or any coefficient ring in which k is invertible. For a fine vertex v in its minimal coarse carrier, take its barycentric vector b(v) in the free module on the carrier vertices. If a fine oriented simplex has vertices v_0,…,v_j, set
```
r_j[v_0,…,v_j] = b(v_0) ∧ ... ∧ b(v_j).
```
Interpret wedge coordinates as oriented coarse faces in the same carrier. A fine cell on a common coarse face uses the same barycentric labels from either side, with the missing coordinates zero. The boundary of an exterior product is contraction by the sum-of-coordinates functional, which is 1 on each b(v_i). Thus r is a chain map. It is equivariant for all coarse vertex permutations preserving the subdivision, including deck inversion, and therefore descends to the projective quotient. The chain map sends each fine oriented seam edge to 1/k of its parent and each fine oriented triangle to 1/k² of its parent (normalized length and area). Hence rI=identity in every dimension. Across multiple refinements the barycentric maps compose exactly, and so do their exterior powers.

Over F₂ this is canonical whenever k is odd. In particular **every fine face has the same nonzero area receipt modulo 2**, so restriction of a fine face-coefficient word to its coarse face is the XOR of all its k² descendants. Odd refinements really compose on the marked coordinates, not just on cycle dimensions.

## Even seam: obstruction and a pentagonal workaround

Let k be even. A midpoint fine vertex on a coarse edge is fixed by swapping the two coarse endpoints. A carrier-local binary retraction equivariant for that swap would have to send it to an invariant combination of the two endpoints, hence 0 or their sum. Both have augmentation zero. But a chain retraction must preserve augmentation there: the fine midpoint is joined to a fixed coarse endpoint by a fine 1-chain, whose boundary makes their augmentation equal. So there is **no** carrier-local, edge-reversal-symmetric binary chain retraction at an even refinement. The problem is the midpoint, not homology or cardinality.

The paper's order-five rotation survives even scales. Choose a single coarse vertex in the minimal carrier of each fine vertex, orbit by orbit under that rotation. Any stabilizer acts trivially on the at-most-three carrier vertices since its order divides five. This makes the choices equivariant and keeps coarse vertices fixed. On a fine edge use the coarse edge between its two images, or zero if they coincide. On a fine triangle use the containing coarse face if its boundary maps to that face's full boundary, otherwise zero. The edge/face rules agree on the shared seams and give a chain map. By uniqueness of a chain in a coarse edge with the specified boundary, rI fixes edges; applying the same argument in one face proves the retraction for faces. The split is noncanonical, but all levels can use the *same* fivefold rotation.

## Exact state and refresh decomposition

Let Z_f be the binary edge cycle space and h_f the orientation-cover bit. Subdivision induces the identity under the usual identification of H₁(Q_f;F₂) with F₂, and its retraction is the inverse on this homology. Thus
```
Z_fk = I Z_f ⊕ (ker r₁ ∩ Z_fk),    h_fk(c)=h_f(r₁c).
```
The boundary map is an isomorphism ker r₂ → ker r₁∩Z_fk. For surjectivity, a residual cycle has zero homology, so take any face filling b, then replace it with b−I r₂b, which has the same boundary and is in ker r₂. For injectivity, the sole nonzero binary face cycle is the sum of all fine faces, and it projects to the nonzero sum of all coarse faces. A basis can be chosen independently in each parent triangle. Pick a child face that maps to the parent (there is at least one since rI=id). Each other child mapping to zero is its own basis element; each other child mapping to the parent is paired with the chosen child. The boundaries of these local receipts are independent fine-cycle modes. For an odd scale this is simply the even subspace on each parent patch.

Since dim Z_f=10f², the extra modes have dimension 10f²(k²−1). For the paper's f=120 one may use the tower 1→3→15→30→60→120. Its initial ten cycle bits are supplemented by 80, 2,160, 6,750, 27,000 and 108,000 local modes. The first two transitions have full barycentric symmetry; the even scales use the same order-five symmetry as the paper. At step 60→120, refreshing only the 108,000 new modes randomizes the fine layer without changing *any* coarse cycle coordinate, including its sheet bit. This is a different promise from refreshing uniformly through the full 143,999-dimensional space of faces at fixed sheet bit: it preserves 35,999 additional coarse coordinates and does not automatically inherit the paper's observation bound.

The distinction parallels the archive's [registered interval endpoints and winding](https://github.com/eliottcassidy2000/abstract-structures/blob/a1ea7eb468ff53afe14411d660e9a9aa36a14eb3/abstract-concepts/registered-interval-endpoints-winding.md): a coarse cycle class alone is blind to the marked route maps. It also gives a concrete multilevel version of the [named overlap precision test](https://github.com/eliottcassidy2000/abstract-structures/blob/cf75150155a9bc4a9d4fe8ca9b6eeb790374231c/abstract-concepts/marked-overlap-monodromy-precision-filtration.md), with explicit compatible restriction maps rather than independently reconstructed shadows. Neither comparison is a claim about the existence of an absolute shtuka.

## Replay: local odd-scale area receipts

This checks all 287,980 fine triangles for odd k through 119. Each integer barycentric determinant has absolute value k; scaling columns by 1/k gives normalized area 1/k². Modulo 2 every determinant is odd. On the boundary each signed 2-by-2 edge numerator determinant is k.
```js
let cells=0;
function det3(A){return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);}
for(let k=1;k<=120;k+=2){
 const v=(i,j)=>[k-i-j,i,j];
 let n=0;
 for(let i=0;i<k;i++)for(let j=0;i+j<k;j++){
  const odd=A=>{if(Math.abs(det3(A))!==k || !(det3(A.map(w=>w.map(x=>x&1)))&1))throw Error([k,i,j]);n++};
  odd([v(i,j),v(i+1,j),v(i,j+1)]);
  if(i+j+1<k)odd([v(i+1,j),v(i+1,j+1),v(i,j+1)]);
 }
 if(n!==k*k)throw Error(k);
 for(let i=0;i<k;i++){const [x,y]=[v(i,0),v(i+1,0)];if(x[0]*y[1]-x[1]*y[0]!==k)throw Error('edge')}
 cells+=n;
}
console.log(cells);
```
