# Exact Grassmannian determinant height and a two-probe local law

This extends [Euler's spherical norm-form metric](https://github.com/eliottcassidy2000/math/commit/6553c215) from ordinary linear probes to probes that are themselves k-planes. It gives a finite chart for the determinant budget, and a sharp test of when two charts may share a probe. It does not supply the arithmetic section estimate.

## Archimedean: only use decomposable probes

For a nonzero decomposable k-vector F in the standard Hermitian exterior power of C^R, let X be an R-by-k matrix of variables. Write P_F(X) for the alternating determinant pairing with X₁∧…∧X_k. For example if F=f₁∧…∧f_k, it is the determinant of (f_iᵗ X_j). Let Q be a Haar orthonormal k-frame, and set H_0=0, with H_j the usual harmonic numbers. Then

    ∫ log|P_F(Q)| dQ = log||F|| − (1/2) Σ_(j=1)^k [H_(R−j) − H_(k−j)].

The unitary group acts transitively on unit decomposable vectors (complex conjugating Q leaves its law unchanged), reducing to the top k-by-k minor. Take a standard complex Gaussian R-by-k matrix Z=QT via QR with positive diagonal. Q is Haar. The determinant of the top k rows of Z is the top minor of Q times det(T). In a Gaussian QR factorization with b rows, the squared jth diagonal is gamma distributed with shape b−j+1, by orthogonal projection on the complement of j−1 previous columns. Its expected log is H_(b−j) minus Euler's constant. Compare b=k in the square top block and b=R in the full QR. Subtraction proves the formula and logarithmic integrability.

For a product of N such determinant forms, add N times the displayed constant to the Haar log integral. This gives exactly the sum of the exterior log norms. The same holds with several ranks on one Haar full flag: evaluate each factor on its indicated prefix of the flag and sum its rank-dependent constant. No independence of the prefixes is required. This is a multiplicative evaluation metric on the determinant forms, not a Hilbert coefficient norm.

## Finite places, number-field norms, and the flag caveat

By Cauchy–Binet the Plücker coordinates are precisely the coefficients of the distinct maximal minors of X. Distinct row subsets use disjoint monomial supports, and each monomial gets one signed coefficient. Thus the coefficient Gauss norm at a finite place is exactly the exterior supremum norm on F. Multiplicativity of the Gauss norm gives exact pushforward under the polynomial norm of a finite extension, with local exponent Σ_(w|v) f(w/v) min_I w(F_I) in uniformizer valuations. This also handles ramification. At infinity averaging the product of conjugate determinant forms adds the individual logarithmic norms by the formula above. After dividing by the cover degree, in the matching absolute-height conventions this recovers the original determinant height exactly. The norm on fixed-rank factors composes in towers, since the polynomial norm itself does. The construction can be used with each rank of a flag without changing the coordinates or inferring a wedge height from separate line heights.

An individual determinant polynomial of positive rank is irreducible: change coordinates to the determinant of a generic k-by-k block. Its singular-matrix locus is the closure of the image of matrix products with internal dimension k−1, hence irreducible, and the determinant is not a proper power since it is separately linear in its entries. Thus in fixed rank the norm polynomial recovers the projective orbit of the Plücker point with multiplicity, by factorization. If ranks of a flag are recorded separately, their orbit marginals need not recover *which* conjugate pieces belong to the same flag. For coupled flag incidence an additional joint mark may still be needed.

## Exact finite law for two determinant reads

Over F_q the nonzero test P_F(U) for a uniform k-plane probe U is equivalent to U being complementary to the annihilator A of the chart F. Write a=R−k>0. The one-chart success probability is

    p₁ = q^(ak) / [R choose k]_q
       = (Π_(i=1)^k (1−q^(−i))) / (Π_(i=a+1)^(a+k) (1−q^(−i))).

Indeed complements to a fixed A are graphs of the q^(ak) linear maps from any fixed complement to A. The Gaussian binomial in the denominator specializes at q=1 to the ordinary subset count; the formula here additionally retains whether a determinant read succeeds.

For two annihilators A,B of dimension a, set s=a−dim(A∩B), so s≤min(a,k). The exact two-chart success probability is

    p₂ = p₁ Π_(i=1)^s(1−q^(−i)).

More strongly, conditional on U∩A=0, the entire distribution of dim(U∩B) is the nullity of a uniform s-by-s F_q matrix. To see this, fix V=A⊕C, let D=A∩B, and let C₀ be the image of B in C (dimension s). Modulo D, B is the graph of a fixed map C₀→A/D. Conditional on the first success U is a uniform graph T:C→A; subtract the fixed map from the restriction of T modulo D. This gives a uniform square matrix, with kernel exactly the intersection in question. Its invertibility probability gives p₂.

The success indicators are *positively correlated* if s<min(a,k), and *negatively correlated* at maximal separation s=min(a,k). To compare p₂/p₁ with p₁, by symmetry take k≤a. For s=k the denominator in p₁ is strictly below one. For s<k, Π_(i=s+1)^k(1−q^(−i))≤1−q^(−k), whereas Π_(i=a+1)^(a+k)(1−q^(−i))>1−q^(−k) by the union bound and Σ_(i>a)q^(−i)=q^(−a)/(q−1). The strict inequality also holds at q=2 and a=k because the finite sum is strictly below the infinite one. Thus independent read budgets fail in opposite directions on opposite sides of the intersection threshold.


## A common overlap reduces many probes to a matroid, not a pairwise table

Suppose the a-dimensional annihilators A_i all contain the same D of dimension a−1. Their images in V/D are lines L_i in a (k+1)-space. Every successful U injects to a hyperplane in V/D avoiding all those lines; conversely each such hyperplane has q^(k(a−1)) lifts, given by independent graph maps into D. If M is the linear matroid of the marked directions and r is their rank, the exact number of common probes is

    q^(k(a−1)) · q^(k+1−r) · χ_M(q) / (q−1),

where χ_M(t)=Σ_J (−1)^|J| t^(r−r(J)). Indeed the number of linear functionals nonzero on every marked direction in a (k+1)-space is Σ_J (−1)^|J| q^(k+1−r(J)) by inclusion-exclusion; each eligible projective hyperplane is counted q−1 times. This directly identifies the data that is discarded by pairwise rates.

For three distinct lines, compare an independent triple with a triple of rank two (possible for every q when k≥2). All three annihilator pairs have the same intersection D in both cases, as does the triple, but the probe counts differ by q^(ak−2). In the quotient the avoiding hyperplanes number q^(k−2)(q−1)^2 for the independent triple and q^(k−1)(q−2) for the rank-two triple: the two nonzero values in the latter must also have nonzero linear combination on the third line. Apply the same lift factor. In particular in binary rank four at k=2 the independent triple has four common probes and its dependent counterpart has none. This is a concrete failure of a pairwise ledger (even with the dimension of the common intersection supplied), not a failure of the determinant norm construction.

## Exact finite replay

Enumerates reduced row-echelon bases and checks the one- and two-chart counts and both correlation signs. Expected: 694 cases.

```js
const assert=require("node:assert/strict");
function subs(R,k,q){
 const out=[];
 function piv(P,j){
  if(P.length<k){for(let x=j;x<R;x++)piv([...P,x],x+1);return;}
  const B=P.map(x=>Array.from({length:R},(_,i)=>Number(i===x)));
  const free=P.flatMap((x,i)=>Array.from({length:R},(_,y)=>[i,y]).filter(([,y])=>y>x&&!P.includes(y)));
  function visit(l){
   if(l<free.length){const [i,j]=free[l];for(let a=0;a<q;a++){B[i][j]=a;visit(l+1);}return;}
   const U=[];
   for(let t=1;t<q**k;t++){
    const c=B.map((_,i)=>Math.floor(t/q**i)%q);
    U.push(Array.from({length:R},(_,i)=>B.reduce((s,r,j)=>s+c[j]*r[i],0)%q).reduce((s,x,i)=>s+x*q**i,0));
   }
   out.push(new Set(U));
  }
  visit(0);
 }
 piv([],0);return out;
}
let cases=0;
for(let q of [2,3])for(let R=2;R<=(q===2?5:4);R++)for(let k=1;k<R;k++){
 const a=R-k, probes=subs(R,k,q), kernels=subs(R,a,q);
 const A=kernels[0], good=probes.filter(U=>![...U].some(u=>A.has(u)));
 assert.equal(good.length,q**(k*a));
 for(const B of kernels){
  const inter=1+[...A].filter(u=>B.has(u)).length;
  const s=a-Math.round(Math.log(inter)/Math.log(q));
  let gl=1;for(let i=0;i<s;i++)gl*=q**s-q**i;
  const hits=good.filter(U=>![...U].some(u=>B.has(u))).length;
  assert.equal(hits,q**(k*a-s*s)*gl);
  if(s<Math.min(k,a))assert(hits*probes.length>good.length**2);
  else assert(hits*probes.length<good.length**2);
  cases++;
 }
}
console.log({cases});
```
