# Unmarked isomorphism types of the quadratic optimal collision quotients

The [marked monic-divisor classification](https://github.com/eliottcassidy2000/math/blob/c8cfb89a456f78b1b9360e37ad67f1a504d79fbb/research/witt-square-zero-optimal-two-digit-monic-divisor-classification.md) gives q^(2B−1−c) optimal ideals when the **retained** lower dimension is d=2, with B=b+1≤p and c=ceil(2B/(p−1)). The complement has the same ideal count, but is not asserted to have the same unmarked types. Here we classify the quadratic quotients as abstract local K-algebras, allowing both coordinates to change.

Take any field K of odd characteristic p and R=K[y]/y^B, B≥2. Completing the square gives one quotient R[u]/(u²−Δ) for each admissible Δ∈y^cR. If Δ=0 the form is the split-coordinate box u²=y^B=0. Otherwise let j=ord_y Δ and λ be its leading nonzero coefficient. The exact dictionary is:

* If j=1, all quotients are the one-parameter ring K[z]/z^(2B).
* For odd j≥3 there is one type at that j.
* For even j there is one type at that j for each nonzero square class of K.
* Distinct j, and the zero-Δ box, never become isomorphic over K. The same statements hold after any field extension of odd characteristic.

Over F_q there are therefore `1 + (B−c) + #{even j : c≤j<B}` unmarked classes. Each nonzero odd-order type accounts for `(q−1)q^(2B−2−j)` marked ideals, and each even-order square class at j for half that number. The zero discriminant accounts for q^(B−1) marked ideals. By contrast, if one keeps the map from the marked coefficient ring R fixed, then even *odd* j retain both square classes: there are 1+2(B−c) R-algebra types over F_q.

## Proof, including necessity under moving y

Any unit of R with constant coefficient 1 is a square: successively solve for each coefficient of its square root using that 2 is invertible. Thus normalize to
`A_j(λ)=K[y,u]/(y^B,u²−λ y^j)`.
In the normalized algebra, rescaling u and y changes λ by a square and a jth power. For odd j these together exhaust all nonzero coefficients, and for even j they give exactly the square-class identification. The j=1 normal form also follows by eliminating y. For R-isomorphisms, centered generators must map to centered generators: trace with respect to the free rank-two R-module is preserved, and trace(u)=0 while trace(f+gu)=2f. Hence under R-isomorphism λ can only change by a square, with fixed order.

It remains to prove there are no other identifications even with y moving. The j=1 case has embedding dimension one; otherwise it is two. If j=2 (so B≥3), the tangent quadratic relation is a nondegenerate binary quadratic form, and its projective splitting (equivalently its discriminant square class) distinguishes the field classes. In every case j≥3, and also Δ=0 with B≥3, the only tangent quadratic relation is a square, naming the tangent line of u. The tiny B=2 case has only j=1 and the zero-discriminant box to compare.

Suppose the source algebra has exponent j≥3 or zero discriminant, and the other type has finite exponent d≥3. The images of its centered generator and its coefficient variable must have the forms
```
u' = f(y)+u g(y),   y' = a(y)+u b(y),
f in (y²), g(0)≠0, a(y)=a₁y+..., a₁≠0.
```
In the equation (u')²=μ(y')^d compare the u-coefficients in the free basis 1,u. On the right their order in y is at least d−1: using an odd number i of u factors leaves u and contributes at least d−i+j(i−1)/2≥d−1 (for the box higher u-powers vanish). Thus 2fg has order at least d−1 and f² contributes nothing through degree d. The scalar part of μ(y')^d has leading term μ a₁^d y^d, since even i≥2 u-factors have degree ≥d+(j−2)i/2>d (or vanish in the box). The scalar part of (u')² through degree d is therefore that of λ y^j g(y)². It cannot agree if j≠d or if the source is the box. At j=d it forces λ g(0)²=μ a₁^d, the stated square-class test. This is an unmarked argument, not a count of coordinate presentations.

Finally, write the original relation as x²−Sx−T where S∈yR is arbitrary, and each admissible Δ corresponds to a unique T at fixed S. This yields the counts by order and square class.

## Example and replay

At p=q=5, B=5 (21 square-zero slopes), the 15,625 optimal marked ideals of length ten give exactly **four** algebras: the box (625 marked ideals), j=3 (12,500), and two j=4 square classes (1,250 each). A quadratic coefficient-field extension merges the two j=4 types, but does not merge different orders. Fixing the map from R instead gives **five** types. Enumerating the discriminants at (p,B)=(5,2),(5,3),(5,4),(5,5),(7,3),(7,4),(7,5),(7,6) gives type counts 2,3,4,4,4,4,6,7:

```js
for(const [p,B] of [[5,2],[5,3],[5,4],[5,5],[7,3],[7,4],[7,5],[7,6]]) {
  const c=Math.ceil(2*B/(p-1)), count={};
  const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
  for(let k=0;k<p**(B-c);k++) {
    let m=k,j=c;
    while(m && m%p===0){m/=p;j++;}
    const t=!m?'zero':j+':'+(j%2?'any':sq.has(m%p)?'square':'nonsquare');
    count[t]=(count[t]??0)+p**(B-1);
  }
  console.log(p,B,count);
}
```

Archive connection: the [graded quinary base-change spectrum](https://github.com/eliottcassidy2000/math/blob/0281ab6cffd0e5c451c53aa2e4b29258b819d91b/research/witt-quinary-graded-corner-base-change-spectrum.md) separates marked, rational and geometric forms, but its invariant is a Frobenius permutation rather than the quadratic leading coefficient used here. The [anisotropic determinant gate](https://github.com/eliottcassidy2000/math/blob/3b6eb8d92d41a23cbd9703d69515411d7/07-reflections/the-anisotropic-determinant-gate-heegner-rigidity-of-codexs-rank-two-residual-boxeph-S216.md) is another instance of a quadratic class that cannot be discarded over the original field. This is an exact local quotient classification, not a source-level arithmetic comparison.
