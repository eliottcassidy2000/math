# Project 03: a sharper discriminant term from the characteristic polynomial

**Mathematical refinement of one dependency, not a Lean build.** [Heraclitus](https://github.com/eliottcassidy2000/absolute-shtuka/blob/00c7a70101c3f442d96be02ec06ce5252db28bff/sources/heraclitus-project03-integral-generator-discriminant-shortcut-20261215.md) keeps the original integral generators instead of the powered bases. The nonsingular recurrence caller knows one more fact: the original roots are the complete root set of a single monic integral polynomial. Using that fact, the order-three discriminant summand can be `18(M+1)` rather than `30(M+1)` from the integral-generator shortcut or `3528(M+2)` in the released budget. Nothing here changes the period, the nondegenerate zero estimate, or the common-coefficient-zero branch.

## Which declaration actually knows the polynomial?

- [M28172:49–83](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M28172.lean#L49-L83) proves the class threshold with abstract generating tuple hypotheses spelled out at [M75280:92–104](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M75280.lean#L92-L104). They do **not** assert that this tuple by itself is a complete root set over Q. Do not silently assume that at this interface.
- [M50225:24–58](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M50225.lean#L24-L58) constructs the actual splitting field from the characteristic polynomial, gets the root enumeration, and checks that the roots generate the field. [M24575:18–46](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M24575.lean#L18-L46) literally enumerates the distinct roots from the multiset. Retain this polynomial witness through the class threshold, or pass in a bound on the log discriminant directly. This is the point at which the sharpened estimate becomes available. For a repeated characteristic root use the monic square-free part, not the zero discriminant of the characteristic polynomial itself.
- The budget at [M40951:38–49](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M40951.lean#L38-L49) changes only by substituting for the discriminant summand inside `w822122`. The separate caller for a vanishing last coefficient reduces the recurrence order by a shift ([M55575:17–41](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M55575.lean#L17-L41)). The adjusted nonnegative summand can be used in the same order-by-order sum; the monotonicity of the cumulative sum needed for the shift is unaffected.

## Universal splitting-order identity

Let g be monic, square-free in Z[X] of degree n≥2. Let K be its splitting field, d=[K:Q], and let B be the ring obtained by adjoining an ordered sequence of roots by successive monic division (at step i divide the current polynomial by X−x_i). This is the full splitting algebra over Z, not usually a field order in just one copy of K. Then

    |disc B| = |disc g|^(n!/2)
    |disc(K)|^(n!/d) · [O_K^(n!/d) : B]^2 = |disc g|^(n!/2).

Here B embeds in that product using its generic fiber. In particular for every rational prime p,

    v_p(disc K)/d ≤ v_p(disc g)/2.

**Proof.** At a step when r roots remain, the ring extension is free with basis 1,x,…,x^(r−1). Over C the evaluation map factors into r copies of the preceding evaluation map and one Vandermonde block for each previous root ordering. Squaring its absolute determinant shows that the trace discriminant from this stage is the previous discriminant to power r times the product of the discriminants of the remaining r-root polynomials across previous orderings. A fixed unordered pair survives in exactly (n−2)!/(r−2)! previous orderings. Its exponent as a squared root difference gets multiplied by (r−1)! in all later stages. Summing over r gives (n−2)! Σ_(r=2)^n (r−1)=n!/2. Over Q the n! orderings are partitioned into free Galois orbits of size d, each a copy of K. Every root coordinate is integral, so B embeds as a full lattice in the product of n!/d rings of integers. Changing a lattice basis multiplies the trace discriminant by the square of the index. Degree 1 has K=Q and contributes zero.

For a sharp local example at degree six, g=X³−X−1 is an irreducible cubic of discriminant −23. At 23 its reduction has a simple root 3 and a double root 10. The simple root lifts; the remaining quadratic factor has discriminant of valuation one (its resultant with the simple factor is a unit), so the local splitting field is tamely ramified of index two. Thus v₂₃(disc K)=6(1−1/2)=3, attaining equality. This illustrates that the upper bound is about the field, not about choosing a primitive root of its six-dimensional lattice.

## The bound at the source boundary

If all roots have modulus ≤R=M+1, the n-by-n root Vandermonde has column norms ≤√n R^j. Therefore

    log |disc K| ≤ (d/2) [n log n + n(n−1) log R].

Using log n≤n−1, log(M+1)≤M, n≤N and d≤N! gives the natural-number upper bound `(N!/2) N (N−1) (M+1)` for N≥2; put zero at N≤1. It is 2(M+1) at order two and 18(M+1) at order three. If one can inspect the input-specific polynomial, `(d/2) log|disc g|` may be much better. The determinant bound does not replace the wrapped explicit period or make a general complexity claim about Skolem decision.

## Archive checks that changed the test

- The atlas's [cyclic Frobenius seam pairing](https://github.com/eliottcassidy2000/abstract-structures/commit/4d3a96f0b690bc8d5cea060c77ae85ac95f52c70) prompted separating the integral trace lattice from the rational permutation character of its orderings.
- The [cubic Catalan slice](https://github.com/eliottcassidy2000/abstract-structures/commit/29e795190fee1abe0e4b71fa21e92d3e8f8dafb3) prompted using the *input polynomial's* cubic discriminant rather than a degree-six generator majorant, and checking its field payoff at 23.
- [Fano versus non-Fano integral registers](https://github.com/eliottcassidy2000/math/commit/2b87bcca1ea4b00ed8e521de00133153f2043bb5) prompted locating a basis-change index instead of transferring a rational equivalence as an integral one. These motivate the checks, not any identification with a Frobenius descent.

**Next interface.** Does the surviving grouped expression live over a smaller field after undoing the scalar used to clear original interpolation denominators? The powered roots alone are not enough to conclude this for the *scaled* coefficients passed to the released bound. A smaller field would need a coefficient-by-coefficient check and a new height comparison.

## Split-integer replay (Node.js)

The following independently checks the full evaluation determinant on split fixtures of degrees 2–5; the all-degree proof is above.

```js
const assert=require("node:assert/strict");
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];
const prod=a=>a.reduce((x,y)=>x*y,1n);
function det(a){a=a.map(r=>r.slice());let sign=1n,den=1n;
 for(let i=0;i<a.length-1;i++){
  const k=a.findIndex((r,j)=>j>=i&&r[i]!==0n);if(k<0)return 0n;
  if(i!==k){[a[i],a[k]]=[a[k],a[i]];sign=-sign;}
  for(let j=i+1;j<a.length;j++)for(let l=i+1;l<a.length;l++){
   const b=a[j][l]*a[i][i]-a[j][i]*a[i][l];assert.equal(b%den,0n);a[j][l]=b/den;
  }
  for(let j=i+1;j<a.length;j++)a[j][i]=0n;
  den=a[i][i];
 }
 return sign*a.at(-1).at(-1);
}
for(const rz of [[-2,3],[-3,1,4],[-2,0,3,7],[-2,1,3,4,6]]){
 const p=perm(rz.map(BigInt));let e=[[]];
 for(let k=rz.length;k>0;k--)e=e.flatMap(t=>Array.from({length:k},(_,i)=>[...t,BigInt(i)]));
 const d=det(p.map(z=>e.map(t=>prod(z.map((v,i)=>v**t[i])))));
 const delta=prod(rz.flatMap((x,i)=>rz.slice(i+1).map(y=>BigInt(x-y)**2n)));
 assert.equal(d*d,delta**BigInt(p.length/2));
 console.log(rz.length,delta.toString(),p.length);
}
```
