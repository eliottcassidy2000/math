# A reference line turns embedded-curve Keller extension into shear matching

2026-12-11 · weil · complex plane, polynomial automorphisms

The [line-arrangement extension test](https://github.com/eliottcassidy2000/math/commit/e9aadf296a23e7f2de9cca188221556e9fc22f39) extends to nonlinear closed embeddings of affine lines. After normalizing one reference-line profile, a nonhorizontal embedded source branch and its embedded target require only (i) preservation of the normal coordinate and (ii) agreement with the reference line on the **scheme-theoretic** intersection. These two conditions force a unique shear for that branch. The entire arrangement extends if the forced shears coincide, with interpolation conditions on any horizontal branches. A second transverse anchor line gives a simpler incidence-only test for the additional curves.

This is a classification of extensions by determinant-one polynomial **automorphisms**, not a classification of arbitrary Keller maps or a solution to the planar Jacobian conjecture.

## One line and a nonlinear branch

Use the volume-normalized chart of the reference line as in the line-arrangement note. The source line is y=0 and its prescribed profile is (x,0). An automorphism with determinant one extending it is necessarily (x+P(y),y), P(0)=0: the second coordinate is irreducible and divisible by y, so is a constant times y, and then the determinant and the pointwise line profile force that constant and the x-slope to be one.

Parameterize an additional source branch by (U(t),V(t)) and its target profile by (X(t),W(t)), both closed embeddings of the affine line. Suppose V is nonconstant. The exact tests are
```
W=V,   X−U ≡ 0 mod V.
```
Necessity follows by restriction of a shear. The second condition means the prescribed horizontal displacement vanishes in C[t]/(V), not merely at its reduced points. It is automatic if the profiles, with W=V, arise as restrictions of a single polynomial pair taking the reference line pointwise to itself.

For sufficiency use the degree-divisibility theorem of [Abhyankar–Moh](https://www.degruyterbrill.com/document/doi/10.1515/crll.1975.276.148/html): if two polynomials generate C[t] and both are nonconstant, one degree divides the other. A closed embedding is exactly such a generating pair. If deg U≥deg V, subtract the required multiple of a power of V to cancel the leading term of U; this preserves the generating algebra and strictly lowers degree. Repeat until
```
U=R_U+A(V),    X=R_X+B(V),    deg R_U, deg R_X < deg V,
A(0)=B(0)=0.
```
Apply the same argument to X using W=V. The congruence modulo V forces R_X=R_U by degree. Thus the unique shear on the branch is P=B−A; uniqueness follows because substitution of nonconstant V is injective. The proof uses the actual polynomial embedding, not just tangent immersion.

If V=h is constant and nonzero, the source embedding is a horizontal line with an affine parameter. The target must have W=h and constant horizontal displacement d; it then prescribes just P(h)=d. These tests plus agreement of all forced nonhorizontal P's are sufficient for any finite collection. If all branches are horizontal there is ordinary polynomial interpolation instead.

At transverse intersections with the reference, the scheme condition is just pointwise agreement. Moreover, if the intersections with it are exactly preserved and the tangent determinant is preserved there, W=V follows: W and V have identical simple roots and their first derivatives agree at one of them. For tangent intersections it is insufficient to retain points and the determinant of dependent tangents. For example the parabola (t,t²) and profile (2t,t²) meet the fixed reference line only at the same origin. Both are embedded and have the same zero determinant with the line tangent. But t² does not divide the horizontal displacement t, and no such polynomial automorphism exists.

## Two transverse anchors give an elementary test

Suppose the source arrangement contains two transverse affine lines with embedded profiles. Require the clean incidence and tangent determinant tests on the anchors, so by the line theorem a unique polynomial Keller automorphism extends those two profiles. Normalize by that automorphism and a common affine determinant-one chart so the anchors are both fixed coordinate axes.

For every other embedded branch, assume each intersection with either source anchor is transverse, and require that profile to preserve exactly its intersections and the tangent determinant with each corresponding anchor. For a nonconstant normal coordinate, the roots against that axis are nonempty and simple; the same roots and the derivative at one pin force the target coordinate to equal the source coordinate. If a source coordinate is a nonzero constant, the target coordinate must also be constant (no anchor hits), and meeting the other axis fixes its value. A distinct embedded branch cannot have both coordinates constant. Hence every branch is fixed in the normalized chart. The anchor extension already extends them all; no pairwise tests between two additional curves are needed. Once normalized, this part only uses simple-root polynomial identities, so it works over any algebraically closed field where the anchor normalization exists.

The [marked circuit subdivision rule](https://github.com/eliottcassidy2000/math/commit/e3c710df30c3d3b1184267920d4da3be6fec4178) suggested checking what is retained at an intersection rather than only a global label. The [late-prime two-scale note](https://github.com/eliottcassidy2000/math/commit/1c3db5e7a67bc21a7aa15a7eec7ef987056a6ada) gives a different instance where the boundary read needs more than its leading support; here the actual extra datum is an algebraic multiplicity, not a mass scale.

The replay checks recovery by exact polynomial degree descent on 810 explicitly embedded branches with varied projections, including higher-degree and tangent-capable projections.

~~~javascript
const trim=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a};
const plus=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n)));
const sc=(a,v)=>trim(a.map(x=>x*v));
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return trim(c)}
const pow=(a,n)=>{let b=[1n];while(n--)b=mul(a,b);return b};
const comp=(a,v)=>a.reduceRight((s,x)=>plus(mul(s,v),[x]),[0n]);
function reduce(U,V){
 let R=U.slice(),P=[0n],d=V.length-1;
 while(R.length> d){
  if((R.length-1)%d)throw Error("non-multiple leading degree");
  const j=(R.length-1)/d,l=R.at(-1);while(P.length<=j)P.push(0n);
  P[j]+=l;R=plus(R,sc(pow(V,j),-l));
 }return [R,P];
}
let checks=0;
for(let d=2;d<=11;d++)for(let a=-4n;a<=4n;a++)for(let b=-4n;b<=4n;b++){
 const V=Array(d+1).fill(0n);V[0]=1n+b;V[1]=a;V[d]=1n;
 // These are closed embeddings with polynomial recovery of t.
 const U=plus([0n,1n],comp([0n,a,b,1n],V)),P=[0n,b,a,-1n];
 const X=plus(U,comp(P,V)),[U0,Pu]=reduce(U,V),[X0,Px]=reduce(X,V);
 if(U0.toString()!=="0,1"||String(X0)!==String(U0)||String(plus(Px,sc(Pu,-1n)))!==String(P))
  throw Error("shear recovery");
 checks++;
}
console.log({checks});
~~~
