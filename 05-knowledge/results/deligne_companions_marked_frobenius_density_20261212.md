# A sharp marked-Frobenius density benchmark for finite companions

**Scope:** finite monodromy, not the construction of companions on arbitrary normal or singular varieties. The classical trace bound below is due to Serre; see [Martin and Walji, Prop. 1.1 and §2](https://arxiv.org/abs/1607.07586). The benchmark here makes its equality case explicit with fixed determinant, full characteristic polynomials, even returns, and actual closed-point Frobenii.

## A diagonal/exchange representation

For m≥1 let V=F₂^m and r=2^m. In the r-dimensional rational space with basis e_x, x∈V, let X(a)e_x=e_(x+a) and Z(b)e_x=(−1)^(b·x)e_x. The 2r² signed matrices M(a,b,z)=(−1)^z X(a)Z(b) form a group E. The center is ±I: the commutator with X or Z records the nondegenerate dot product. All joint diagonal eigenspaces of Z are distinct coordinate lines and X permutes these transitively. Consequently the representation σ is absolutely irreducible.

Use G=E×C₂ and define ρ(M,t)=M and ρ′(M,t)=(−1)^t M. Both are irreducible and their determinants agree at all g because r is even. The determinant is in fact trivial for m≥2: each nonzero shift is r/2 transpositions, each nontrivial diagonal sign has r/2 negative entries, and the center has even rank. Their even powered matrices agree on *every* marked return, whether or not the original matrices agree.

For a,b not both zero, tr M=0 (an off-diagonal shift, or a sum of a nontrivial sign character), and M²=(−1)^(a·b)I. Hence each of the two square-root eigenvalues occurs r/2 times. A sign twist leaves the whole characteristic polynomial unchanged, not just its first coefficient. At the two elements (±I,1), the monic polynomials (T−1)^r and (T+1)^r are exchanged. These are exactly the two distinguishing elements among 4r².

## Optimality and closed points

For any distinct irreducible degree-r representations of the same finite quotient, choose complex realizations with unitary matrices. Character orthogonality gives the mean square trace difference 2, while its pointwise magnitude is at most 2r. Thus traces, and a fortiori full polynomials, differ on a fraction at least 1/(2r²). Our examples attain equality for both tests, even with the determinant prespecified to be trivial when r≥4. This is a density guarantee rather than a bound on the largest prime or on an arbitrarily chosen finite list.

For an actual Frobenius realization, over a finite field of odd characteristic take the regular linear representation of the constant finite group G, remove the union of all fixed subspaces of nonidentity elements, and quotient the resulting open U by G. U is nonempty over the algebraic closure and geometrically connected. The free finite-group action gives a finite étale G-torsor over the smooth quotient. Hence ρ and ρ′ give lisse sheaves over the same finite-field variety, with signed rational coefficient realizations over each ℓ≠p. By finite étale Chebotarev the two central elements have combined closed-point Dirichlet density 1/(2r²), exactly the set of disagreement for their local polynomials. Either sheaf separately has finite-monodromy companions by transporting its rational matrices; the two distinct sheaves in the example are **not** companions of each other.

## What this tests in the real conjecture

[Drinfeld](https://arxiv.org/abs/1007.4004) builds smooth-variety ℓ′ companions using compatible restrictions to curves, where Lafforgue gives existence, then proves that the resulting data come from a lisse sheaf. [Kedlaya](https://arxiv.org/abs/2008.13053) constructs crystalline companions on smooth schemes over finite fields. The marked test above is about identifiability after a realization exists; it cannot substitute for gluing/existence across a singular locus. It rules out a density loss weaker than the sharp finite threshold or a test using only even powers, even under exact determinant matching. A next valid test is to specify the image of a family of marked curve fundamental groups in a given finite quotient, and check whether their conjugacy classes meet the two exceptional marks. Nonfinite monodromy and singular extension sit beyond that test.

Exact signed-permutation replay (five ranks; characteristic polynomials computed from signed permutation cycles):
```js
function bit(x){let v=0;while(x){v^=1;x&=x-1;}return v;}
function poly(r,a,b,z){
 const f=Array(r+1).fill(0n);f[0]=1n;
 const seen=Array(r).fill(0);
 let used=0;
 for(let x=0;x<r;x++)if(!seen[x]){
  let y=x,L=0,s=1;
  do{seen[y]=1;s*=(-1)**(bit(b&y)^z);y^=a;L++;}while(y!==x);
  for(let j=used;j>=0;j--)f[j+L]-=BigInt(s)*f[j];
  used+=L;
 }
 return f;
}
const out=[];
for(let m=1;m<=5;m++){
 const r=1<<m;let diff=0;
 for(let a=0;a<r;a++)for(let b=0;b<r;b++)for(let z=0;z<2;z++)for(let t=0;t<2;t++){
  const F=poly(r,a,b,z),G=poly(r,a,b,z^t);
  const D=F.some((v,i)=>v!==G[i]);
  if(D)diff++;
  if(F[r]!==G[r]||D!==(!a&&!b&&!!t))throw Error("census");
 }
 out.push([r,4*r*r,diff]);
}
console.log(out);

```
