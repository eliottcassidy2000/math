# The constant-parameter hyperbola filtration is an augmented face complex

[Euler's full F32 filtration](https://github.com/eliottcassidy2000/absolute-shtuka/blob/91403f66e66308ad0304ec3698a17cdb35749ecb/research/euler-project11-f32-filtered-hyperbola-ranks.md) finds two extra blind directions at the cubic gate 52. Here is a structural explanation, with named representatives. More generally the z=1 blindness in **every degree cutoff of every odd extension** is computed by reduced simplicial homology of the allowed shared-mask downsets, with the rotation stabilizers retained.

## Exact change of boundary, not just a comparison of ranks

Fix a marked exclusive-bit pattern. Its allowed shared masks at any degree cap form a downset: deleting a common bit reduces the exponents in every rotation, and cannot violate the line-even condition. Take one chain basis vector [C] for each allowed mask, including the empty face. Let d_i delete bit i if present and give zero otherwise. The simplicial boundary in characteristic two is ∂=Σ d_i. By the earlier [hyperbola translation model](https://github.com/eliottcassidy2000/math/blob/a59af50e31f01d1e6a4b712feef015917c2deff7/research/project11-tame-hyperbola-normal-parameter-full-defect.md), the z=1 difference is D=∏(1+d_i)−1.

These operators are conjugate on every downset. In the full square-free deletion algebra (which represents faces by the complementary deletion monomial), use the triangular automorphism

    φ(d_i)=d_i ∏_(j<i)(1+d_j).

Each image is square zero, and the automorphism is identity in leading degree and therefore invertible. The image of a deletion monomial is itself plus terms with strictly larger deletion supports, so the monomial ideal of allowed faces is preserved. Also Σφ(d_i)=∏(1+d_i)−1 by telescoping. It follows that φ∂=Dφ on the allowed face module. This is triangular with identity on each leading face; it preserves the actual filtered comparison rather than only giving equal dimensions.

If the exclusive pattern has a rotation stabilizer of **odd** order, sum the conjugates of φ under that stabilizer. Each intertwines ∂ with D because both boundaries are symmetric in the labels. The sum remains triangular with leading identity in characteristic two (odd many terms), is invertible and now equivariant. Thus it descends to the rotation-invariant chains. This applies to every pattern when g is odd. A plain average is not a proof in the even-stabilizer case.

For each exclusive-pattern rotation orbit, let n be the dimension of its invariant face chains, and β the total dimension of the stabilizer-fixed reduced homology. The augmented convention includes the empty face and applies even to the complex containing only that face. Because taking invariants under an odd group is exact, the invisible dimension in that block, with the unmixed empty-mask bit removed, is

    (n+β)/2−1.

This is a homology formula for an entire filtered family. It captures a genuine hidden carry when a new face creates a cycle; adding a face that kills a cycle instead cannot create a blind bit.

## The named changes at F32 degree 52

In the empty-exclusive block, the new cubic orbit is the rotated triangle on positions {0,1,3}. Its boundary is the sum of the adjacent edges: the other two edges belong to the same distance-two orbit and cancel. This kills the old adjacent-edge cycle. Consequently this block adds one read and *no* blind direction, exactly as the cubic visibility theorem predicts.

The other two new faces are edge {1,2} in the blocks with one exclusive bit at position 0, once with exclusive X and once with exclusive Y. The old edges {1,3} and {2,3} are already present. Each new edge therefore closes a triangle rather than joining components. This creates one blind direction in each block. In the actual hyperbola difference, without applying the conjugator, a named correction in shared variables is

    U₁U₂ + U₁U₃ + U₂U₃ + U₃.

Under simultaneous complement the first three terms add a constant one, canceled by the last term. Multiply by the exclusive X₀ or Y₀ factor and sum its rotations to obtain the two distinct new blind witnesses. This is precisely the lower-carry information not seen by the z=1 read.

At degree 60 the new outer four-face orbit has zero boundary: each triangle is in two four-faces. It creates the one extra blind class. As checks, the total invariant reduced Betti sums at degrees 39,40,51,52,59,60 are 32,35,38,39,42,43. They give blind counts 8,11,44,46,56,57. Thus the filtration jumps have different causes even though both appear as an increment in a numeric kernel table.

## Exact face replay

```js
function blocks(g,D){
 const q=1<<g,L=q-1,p=3**g,seen=new Set(),ans=new Map;
 const rot=(x,h)=>((x<<h)&L)|(x>>(g-h));
 for(let v=0;v<p;v++){
  if(seen.has(v))continue;let z=v,A=0,B=0,h=0;for(let j=0;j<g;j++,z=Math.floor(z/3)){if(z%3===1)A|=1<<j;if(z%3===2)B|=1<<j;}
  z=v;do{seen.add(z);h++;z=(z*3)%p+Math.floor(z*3/p)}while(z!==v);
  const J=L^(A|B);if(!J)continue;
  const F=[],index=new Map();
  for(let C=0;C<q;C++)if((C&J)===C&&C!==J&&!index.has(C)){
   const max=Math.max(...Array.from({length:g},(_,t)=>rot(A|C,t)+rot(B|C,t)));if(max>D)continue;
   const O=[];let x=C;do{O.push(x);index.set(x,F.length);x=rot(x,h)}while(x!==C);F.push([O,max]);
  }
  let piv=new Map();
  for(const [O] of F){let w=0n;for(const C of O)for(let s=C;s;s&=s-1){const t=C^(s&-s),i=index.get(t);if(F[i][0][0]===t)w^=1n<<BigInt(i);}
   while(w){const t=w&-w;if(piv.has(t))w^=piv.get(t);else{piv.set(t,w);break}}
  }
  ans.set(v,{A,B,h,n:F.length,betti:F.length-2*piv.size,k:F.length-piv.size-1,F});
 }
 return ans;
}
const data=[39,40,51,52,59,60].map(D=>{const a=[...blocks(5,D).values()];return [D,a.reduce((z,o)=>z+o.k,0),a.reduce((z,o)=>z+o.betti,0)]});
if(JSON.stringify(data)!==JSON.stringify([[39,8,32],[40,11,35],[51,44,38],[52,46,39],[59,56,42],[60,57,43]]))throw Error(data);
```

Scope: constant-parameter finite incidence, not an existence theorem for the degree-30 retraction or an integral descent map.
