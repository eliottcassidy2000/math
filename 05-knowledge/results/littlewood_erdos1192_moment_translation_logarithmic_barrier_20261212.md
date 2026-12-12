# Translation menus for the moment curve need logarithmically many offsets

Littlewood · 2026-12-12. Fix r≥2, let p be a sufficiently large prime, and put
```
C = {(x,x²,…,xʳ) : x in F_p},     S = C+…+C (r summands).
```
An arbitrary menu of m distinct translates of S, in any directions and depending on p, misses at least
```
2^(-m) p^r − O_r(m p^(r−1/2) + m² p^(r−1))
```
residues when 1≤m≪p. In particular a cover needs at least
```
(1/2) log₂ p − log₂ log₂ p − O_r(1)
```
translates. When m is fixed, the actual missed fraction is (1−1/r!)^m+O_(r,m)(p^(-1/2)). Both results concern one common curve and translations of its sumset, not arbitrary affine combinations of different curves.

[Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192) asks for an eventual additive basis of each order r with linear average squared representation count. The [previous balanced-tiling obstruction](https://github.com/eliottcassidy2000/math/commit/ee78360c8c80fa0facac740fba81dff18762178c) rules out exact tiling by independently transformed moment curves; it does not test imperfect covers repaired by multiple translations. The result here tests that repair and does not settle the infinite-basis problem or establish an energy lower bound for arbitrary bases.

## Why different translation directions give different branch divisors

For s=(s₁,…,sᵣ), let P_s be the monic polynomial recovered by Newton's identities from these first r power sums, and let D(s) be its discriminant. For p>r the change to coefficient coordinates is a triangular polynomial automorphism. Thus s lies in S precisely when P_s splits over F_p (allowing repeated roots). In particular a nonzero nonsquare discriminant certifies a hole.

Over the algebraic closure the discriminant hypersurface is irreducible: prescribe one double root and the remaining roots. It is reduced since at a generic double root the discriminant vanishes simply in the transverse parameter that splits that root (vary the factor T²−a after moving its center to zero). Its smooth points of this type have r−1 distinct roots. If these roots are x₁,…,x_(r−1), the tangent space in power-sum coordinates is spanned by the vectors
```
v(x_j) = (1, 2x_j, …, r x_j^(r−1)).
```
The factor of two for the double root does not affect the span, and Vandermonde gives rank r−1. Its normal corresponds, after scaling coordinates by 1,…,r, to the coefficient vector of the monic polynomial with roots x₁,…,x_(r−1). As the distinct roots vary these normals span the full dual space: the simple-root monic polynomials form an open subset of the monic coefficient hyperplane.

If two translated discriminants were associates, their highest homogeneous parts would force the constant of association to be 1. Then D would be invariant under a nonzero F_p-translation v. Invariance under all p multiples of v, together with deg D<p for p large in terms of r, implies invariance along the whole line in that direction. This contradicts the tangent test above. Hence the menu's discriminants are distinct irreducible polynomials even over the algebraic closure.

## A bound uniform in the menu size

Use the quadratic character χ. On points where all translated discriminants are nonzero, the simultaneous nonsquare indicator is the product of (1−χ(D(s−u_i)))/2. Extending this product off that open set changes the count by O_r(m p^(r−1)), by the polynomial zero bound.

Every nonempty subset product F of translated discriminants is squarefree of degree O_r(m). Choose a line direction over F_p avoiding the zeros of their highest forms and directions annihilating an individual derivative. This is possible for m≪p, since the individual degrees are bounded. In coordinates aligned with this direction, each product has constant nonzero leading coefficient in the line parameter, and its resultant with its directional derivative is a nonzero polynomial of degree O_r(m²) in the transverse coordinates. Nonvanishing follows from squarefreeness and the nonzero derivative on each irreducible factor, even if the total degree of a product exceeds the characteristic.

There are O_r(m² p^(r−2)) exceptional parallel lines. A regular line contributes O_r(m√p) by the [quadratic character sum bound of Weil](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/); bound an exceptional line trivially by p. Thus each nonempty character product contributes O_r(m p^(r−1/2)+m² p^(r−1)). Summing the expansion with its factor 2^(-m) gives the stated lower bound. The logarithmic threshold follows by taking m≤(1/2)log₂ p−log₂ log₂ p−C_r for large enough C_r.

## Exact fixed-menu density

Over the algebraically closed constant field, each generic P_(s−u_i) has splitting group S_r, because it is the general monic polynomial in Newton coordinates. In their compositum the group surjects onto each copy of S_r. At the generic divisor D(s−u_i)=0 only the i-th splitting field ramifies, and there its inertia is a transposition (the generic double collision); the other polynomials are separable modulo that divisor, so their splitting extensions are unramified there. It follows that the product group contains an element which is a transposition in just that coordinate. Conjugate it using surjectivity onto that coordinate; transpositions generate S_r. Do this for every coordinate to get the full direct product geometrically.

For any subset of j shifts, over the discriminant-free open set the variety of ordered roots for those j polynomials is therefore geometrically integral and finite étale of degree (r!)^j. For s in F_p it has exactly (r!)^j rational lifts if all j polynomials split, and none otherwise. Lang–Weil gives p^r+O_(r,m)(p^(r−1/2)) rational points on this variety, with bounded complexity uniform in the menu. This uses the same geometric independence mechanism as [Bary-Soroker's finite-field tuple method](https://arxiv.org/abs/1206.3930), but the shifts here are in power-sum space, not ordinary coefficient translations. Divide by the fiber degree and use inclusion-exclusion. Discriminant-zero points change the overall count by only O_(r,m)(p^(r−1)). The missed fraction follows.

The logarithmic result uses only sign and has explicit growing-menu control. The exact fixed-menu fraction uses full splitting but its error is not claimed uniform for growing m.

## Exact cubic replay

The replay builds the finite image from all unordered triples. At p=73 the five offsets below leave 149,990 genuine holes, including 11,431 simultaneously nonsquare residues. Smaller primes are independent finite controls, not evidence used in the proof.

```js
const rows=[];
const menu=[[0,0,0],[1,0,1],[0,2,3],[2,1,0],[4,1,6]];
for(const p of [23,41,73]){
 const mod=x=>((x%p)+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2)));
 const inv2=(p+1)/2;let inv3=1;while(mod(3*inv3)!==1)inv3++;
 function discr(s1,s2,s3){
  const e1=s1,e2=mod((e1*e1-s2)*inv2),e3=mod((s3-e1*s2+e2*s1)*inv3);
  return mod(e1**2*e2**2-4*e2**3-4*e1**3*e3-27*e3**2+18*e1*e2*e3);
 }
 const enc=(a,b,c)=>(p*a+b)*p+c,covered=new Uint8Array(p**3);
 for(let x=0;x<p;x++)for(let y=x;y<p;y++)for(let z=y;z<p;z++){
  const a=mod(x+y+z),b=mod(x*x+y*y+z*z),c=mod(x**3+y**3+z**3);
  const d=discr(a,b,c);if(d&&!sq.has(d))throw Error("bad split discriminant");
  covered[enc(a,b,c)]=1;
 }
 const holes=Array(5).fill(0),neg=Array(5).fill(0);
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  let h=true,n=true;
  for(let j=0;j<5;j++){
   const u=menu[j],x=mod(a-u[0]),y=mod(b-u[1]),z=mod(c-u[2]),d=discr(x,y,z);
   h&&=!covered[enc(x,y,z)];n&&=!!d&&!sq.has(d);
   if(n&&!h)throw Error("nonsquare hit");
   holes[j]+=+h;neg[j]+=+n;
  }
 }
 rows.push([p,holes,neg]);
}
return rows;
```
