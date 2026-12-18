# Width 39 has a signed integer lift: no linear congruence can forbid the Fano target

The [forced balanced Fano transport matrix](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) is a **signed integral combination** of actual permutation transports. Thus no linear congruence valid for all the permutation columns can exclude it, even allowing arbitrary composite moduli. The unknown is a *nonnegative* lift at unit scale, not an integral obstruction to the full signed lattice. This does not weaken the marked-distance restrictions or the lower bounds on symmetric lifts.

Let A have as columns the flattened 35-by-35 triple-permutation matrices and let D be the prescribed flattened target. The [four-orbit integral lift](https://github.com/eliottcassidy2000/math/blob/26bfd8e38857d6cc89b2b19ea14c317a09ebc047/research/septenary39-fano-symmetric-integer-lift-exact-eight.md) gives 8D in the integer column lattice L. To remove the factor eight we prove that the reduction of A mod 2 has the same rank as A over the rationals: **429**.

## Rank ceiling over the rationals

Inside the real functions on the 35 triples of a seven-element set, let U_j be the span of the indicators of triples containing a fixed j-set, for j=0,1,2,3. These are nested and invariant under every permutation: summing the indicators of one-element extensions of a fixed (j−1)-set gives a nonzero scalar multiple of its indicator. Their dimensions are 1,7,21,35. For j=1 the Gram matrix is 10I+5J, because one point lies in 15 triples and a pair lies in five. For j=2 its diagonal is 5, and distinct pair-columns have overlap one precisely when they share a point. Thus its Gram matrix is 3I+BᵀB, where B is the unsigned point-versus-pair incidence matrix. Both Gram matrices are positive definite. The cases j=0 and 3 are direct.

Permutation matrices are orthogonal and preserve these four nested spaces, so they are block diagonal on their successive orthogonal differences, of dimensions 1,6,14,14. Their linear span has dimension at most 1²+6²+14²+14²=429. This is a rank *upper bound*, not a saturation claim.

## Odd minor and signed unscaling

The binary replay below supplies rank at least 429. Consequently there are 429 columns and 429 coordinates forming an **odd determinant** minor: call the positive absolute determinant d. The selected columns are a rational basis of the column space. Since 8D∈L and D is integral, Cramer's rule at these coordinates shows dD∈L. With gcd(d,8)=1, Bézout combines those two signed integral lifts into D∈L. No positivity or symmetry of the Bézout coefficients is asserted. Every signed realization has total coefficient 39 by summing any one source-triple row of its transport matrix.

This complements the known [positive fractional witness](https://github.com/eliottcassidy2000/math/blob/61ff93c52c4bba67356/research/septenary39-fano-orbit-averaged-realization.md): a real linear separator cannot reject the target even with nonnegative weights; a linear congruence cannot reject it even with integer weights. Neither observation disposes of the joint positivity and integrality constraint.

## Binary rank replay

Use `desired`, `perms`, and `cells` from the [integer transport setup](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md). Each column has one bit for each prescribed source-triple image. XOR is exact Gaussian elimination over the binary field.

```js
const piv=Array(1225).fill(0n), bit=Array.from({length:1225},(_,i)=>1n<<BigInt(i));
let rank=0;
for(const P of perms){
 let v=cells(P).reduce((z,k)=>z|bit[k],0n);
 for(let i=0;i<1225&&v;i++)if(v&bit[i]){
  if(piv[i])v^=piv[i];
  else{piv[i]=v;rank++;break;}
 }
}
if(rank!==429)throw Error("full rank mod 2");

```
