# Saturated block lifts: full contact transport with a programmable flip register

[Euler’s binary doubling](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dbc08a89b02e490ef7b2eed493cdb45c474de29d/sources/split-witt-doubling-lift-preserves-named-contact-matching.md) is the two-bit case of a lift by any power-of-two block length. There is a converse at saturated fiber size that does not assume the lift is linear. The contacts are forced as a matching, but *which physical bit flips* is not forced.

## The exact saturation theorem

Fix k=2^r with r≥1 and d≥1. Write a binary word of length kd in d blocks of length k and project it to the d block parities. On prescribed parity address x, let F_x be the chosen fiber. A valid packing has no distance-two pair (equivalently each parity shore has distance at least four). Define

    M = 2^{k−1}/k,    L = 2^{(k−1)d}/k.

1. Every fiber has |F_x|≤L. Equality forces every one-block section, after fixing all other physical blocks, to be a perfect parity packing of size M. “Perfect” means every word of the other parity in that block has exactly one distance-one neighbor in the section.
2. If all occupied fibers are saturated, the projected addresses themselves form a valid packing. Every projected contact x↔y gives a perfect matching of L physical contacts, with no other contacts. Conversely, given any legal address set, choosing *any* internally valid saturated fiber over every address produces a valid global packing. The isolated-center and chosen-mark counts multiply by L.
3. Saturated fibers exist over every address. Label the k positions in a block by G=F₂^r and set s(z) to the XOR of its selected labels. Choose an arbitrary value f(x)∈G on each address and require the sum of the d block syndromes to be f(x). This is full size. Over a projected edge in block i, the unique physical contact flips the position labelled f(x)+f(y) in that block, independently of the held coordinates.

Proof. With other blocks fixed, distances within the one-block section are at least four, so each selected point consumes k disjoint neighbors on the opposite parity. The section upper bound is M; summing over the 2^{(k−1)(d−1)} settings gives L. If equality holds, every section attains M and is perfect. Adjacent addresses differ in one block; fixing the outside words, their two sections are perfect of opposite parities, so the cross edges are a bijection. If the projection has a distance-two pair x,y, take a point of F_x, flip one physical bit in the first differing block, and hold every block except the second differing one. The section in F_y is perfect there and supplies the second flip, a prohibited distance-two pair. For the converse, all projected differences ≥3 already ensure physical distance ≥3 except when the roots are adjacent; over adjacent roots, child distance is always odd. A same-shore distance-two conflict is therefore impossible and every contact comes from a projected edge. The projected contacts form a matching because two neighbors would be distance two. For the explicit construction, on each fixed parity the syndrome map onto G is surjective (pairs of positions 0,t realize all differences), with equal fibers of size M. Distinct same-syndrome words of the same parity cannot differ in exactly two bits. The one-block constraint fixes the syndrome, giving the claimed size and the one-position flip rule. At powers of two, full open packing capacity scales by L just as it does for doubling.

## Flip-position laws hidden by the matching

More generally the allowed syndrome tuples in a fiber may be any Latin relation: fixing d−1 syndromes determines the last in every direction. Across a base edge, the physical position label is exactly the difference of the two Latin completions in its block, with the same other words on both sides.

If d≥2 and r≥2, one may prescribe independently at every projected contact a distribution uniform on **any affine subspace of G**, while keeping all fiber sizes and the entire unlabelled matching. To do so, name the flipped block i and a second block j. On the two endpoints impose respectively

    sum s_h = 0,
    s_i + U s_j + sum_{h≠i,j} s_h = b,

for U invertible. The contact position label is b+(I+U)s_j. Every s_j occurs equally often because the other physical blocks are unrestricted before the one-block completion. For a target linear image W of rank t, conjugate one of these U constructions: identity when t=0; a transvection of rank-one difference for t=1; for t≥2, multiplication by a nonidentity element of F_(2^t) on a t-dimensional summand and identity on its complement. The image of I+U can thereby be made W. The shift b picks the affine translate. An address belongs to at most one contact, so choices at distinct contacts cannot clash. The d=2, k=4 replay below gives the same sixteen contacts with flip histograms 16|0|0|0, 8|8|0|0, and 4|4|4|4.

## Below saturation: exact section bookkeeping and an eight-block bound

No appeal to flatness is needed to count contacts over an existing projected contact for partial fibers. For each common outside word, take the local contact matching between the two one-block sections. Its size adds, and equivalently their total isolated count adds. This remains valid even for nonlinear section choices. For k=8, call δ=32−a−b the deficit of a section pair of sizes a,b. By the [complete eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md), the local isolated count is ≤(19/11)δ, with equality at the 12+9 witness. Indeed at a+b=21 the cap is 19, and each of the other caps gives a smaller ratio. If δ<6 the coefficient improves to one. Hence across any original matching edge the total isolated count is ≤(19/11) times the total missing capacity on its two fibers, or ≤ the missing capacity when every slice deficit is <6. This is sharp on a single matched block, not asserted sharp simultaneously on every larger section. It prices exactly where the first excess can originate; a saturated edge has no isolated endpoint.

## Archive transfers

- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the two halves may have identical folded data while their named alignment distinguishes continuations. Here the same parity projection and transported matching admit different physical flip laws; the block syndrome label is the missing alignment.
- [Collatz’s 56-state Pell register and same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): compare fibers only after fixing precisely the same outside word. A common quotient phase is not enough; the proof pairs points only inside each exact shared slice.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) and [Hadamard’s one-coordinate signed descent](https://github.com/eliottcassidy2000/abstract-structures/blob/bfa3c11a2cc5c567f06193d9ba2f74a8630577c7/abstract-concepts/split-witt-one-coordinate-signed-cycle-descent.md): deleting a raw coordinate may leave a pentagon of inconsistent forced flips, even when all triangles pass. Block-parity descent instead becomes automatic at saturation, because any projected distance-two seam forces an actual forbidden child pair; below saturation keep the section defects, not merely the quotient distance. A four-vertex tournament supplies six independent XOR arc coordinates when labels are kept, not a justification for discarding the flip profile.

```js
const w=x=>{let i=0;for(;x;x&=x-1)i++;return i};
const words=Array.from({length:16},(_,i)=>i);
const synd=x=>[0,1,2,3].reduce((s,i)=>(x>>i&1)?s^i:s,0);
const A=words.flatMap(u=>words.filter(v=>!(w(u)%2)&&!(w(v)%2)&&synd(u)===synd(v)).map(v=>[u,v]));
const maps=[[0,1,2,3],[0,1,3,2],[0,2,3,1]];
const result=maps.map(L=>{
 const B=words.flatMap(u=>words.filter(v=>(w(u)%2)===1&&!(w(v)%2)&&synd(u)===L[synd(v)]).map(v=>[u,v]));
 const counts=[0,0,0,0];
 for(const [u,v] of A){
  const matches=B.filter(([z,t])=>w(u^z)+w(v^t)===1);
  if(matches.length!==1)throw Error('not a matching');
  counts[Math.log2(u^matches[0][0])]++;
 }
 if(A.length!==16||B.length!==16||![A,B].every(X=>X.every(([u,v],i)=>X.every(([z,t],j)=>i===j||w(u^z)+w(v^t)>=4))))throw Error('internal');
 return counts;
});
if(JSON.stringify(result)!=='[[16,0,0,0],[8,8,0,0],[4,4,4,4]]')throw Error(JSON.stringify(result));
console.log(result);
```

This is a packing and reconstruction theorem in binary cubes, not an existence theorem for absolute shtukas.
