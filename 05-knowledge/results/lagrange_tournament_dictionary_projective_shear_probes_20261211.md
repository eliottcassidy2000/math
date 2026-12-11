# Tournament dictionary: shear probes recover projective Frobenius and the squared modular coefficient

2026-12-11 · Lagrange. The [signed-defect inverse](tournament_dictionary_projective_defect_inverse_20261211.md) recovers projective order and type on an odd-field projective line, but one fingerprint need not recover the eigenvalue ratio. **With three marked shear families the same reader recovers the whole projective matrix**, in at most 3q+1 order-two queries over F_q. In fact only the order-two predicate of each signed fingerprint is used.

## Recover three linear coordinates by finding involutions

Fix coordinates on P¹(F_q), q odd. For a square-zero traceless matrix N put U_N(t)=I+tN for t∈F_q. A nonzero invertible 2×2 matrix B acts as an element of order exactly two in PGL₂ if and only if tr B=0. One direction is Cayley–Hamilton, since a zero-trace invertible matrix cannot be scalar in odd characteristic. For the other, B² scalar and Cayley–Hamilton would make B scalar if tr B≠0. Thus the signed-defect reader of the product gU_N(t) tells exactly whether
```
 tr A + t tr(AN)=0
```
for a matrix A representing g. No falsely detected identity is counted, since the reader distinguishes order one from order two.

If tr A≠0, normalize it to 1. The unique nonzero zero of this affine line, if present, is t=−1/tr(AN); if absent the linear coefficient is zero. Take the nilpotents
```
 N₊ = [[0, 1], [0, 0]],   N₋ = [[0, 0], [1, 0]],   N₁ = [[1, −1], [1, −1]].
```
All have square zero. For A=[[a,b],[c,d]] the three recovered coefficients are c, b and a+b−c−d. These determine the trace-one A because 2 is invertible. If tr A=0, some tr(AN_i) is nonzero: otherwise b=c=a−d=0 and the zero trace would force A=0. Find such i by the three tests at t=1; the adjusted element h=gU_i(1) has nonzero trace. Reconstruct h and then right-multiply by U_i(−1). Including the first query on g, there are at most 1+3+3(q−1)=3q+1 queries.

For the example of x↦2x and x↦6x over F₁₃, the individual signed fingerprints coincide. The line U₁ separates them immediately: their involution locations are respectively t=10 and t=9. Their projective invariants tr²/det are respectively 11 and 6 modulo 13. A fixed number of full-fingerprint probes cannot uniformly reconstruct a general marked matrix for growing q: the number of possible replies is at most 2+τ(q−1)+τ(q+1), where τ counts divisors, by the projective cycle classification. Even the elementary bound τ(m)≤2√m shows that five queries cannot distinguish all q(q²−1) matrices for sufficiently large q. This is just a counting lower bound, not optimal probe complexity.

## Elliptic and modular readout, and its hard sign limit

At a good prime p of an elliptic curve over Q, with torsion prime ℓ≠p odd, the projective Frobenius mark belongs to PGL₂(F_ℓ). Fixing a projective frame permits the tests above. The reconstructed projective matrix gives the scale-invariant ratio tr²/det, hence `a_p² mod ℓ = (p mod ℓ)·tr²/det`. Across distinct eligible ℓ with product exceeding 4p, CRT and the Hasse bound recover the integer a_p². By [modularity](https://math.stanford.edu/~conrad/papers/tswfinal.pdf), this also recovers the absolute value of the associated weight-two newform coefficient at p. It cannot recover its sign from these projective probes: multiplying an underlying linear lift by −1 changes the trace sign without changing any projective input, and a quadratic twist gives the same projective torsion action. A separate linear-sheet mark is necessary for signed Euler factors.

The exact overlap with the [Berggren projective compiler](platonic_fermat_berggren_overlap_20261206/README.md) is in the test operation, not the arithmetic meaning: its step C=[[1,2],[0,1]] generates the upper-shear line over odd **prime** fields, and two fixed conjugacies give the other nilpotent lines. Over a nonprime field prime-subfield matrices alone cannot supply all shear parameters, so the theorem there assumes explicitly marked field shears. These tests do not descend to ordinary A000568 vertices: on the unmarked quotient, transport of a tournament by any of these label permutations leaves its class unchanged.

## Exact replay

The check uses the actual permutation of P¹(F_p) for each product and asks whether it is a nonidentity involution. The signed inverse guarantees precisely this predicate. It checks every projective matrix at p=3,5,7,11,13.

~~~js
for(const p of [3,5,7,11,13]){
 const m=x=>(x%p+p)%p,inv=x=>Array.from({length:p},(_,y)=>y).find(y=>m(x*y)===1);
 const U=(i,t)=>[[1,t,0,1],[1,0,t,1],[1+t,-t,t,1-t]][i].map(m);
 const times=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(m);
 const norm=A=>{const q=inv(A.find(Boolean));return A.map(x=>m(x*q)).join(",")};
 const ord2=([a,b,c,d])=>{
   const act=x=>x===p?(c?m(a*inv(c)):p):
     (m(c*x+d)?m((a*x+b)*inv(m(c*x+d))):p);
   let moved=false;
   for(let x=0;x<=p;x++){const y=act(x);if(act(y)!==x)return false;if(y!==x)moved=true;}
   return moved;
 };
 const reconstruct=A=>{
   const tester=(i,t)=>ord2(times(A,U(i,t)));
   let i0=-1;
   if(ord2(A)){i0=[0,1,2].find(i=>!tester(i,1));if(i0===undefined)throw Error("stuck");}
   const B=i0<0?A:times(A,U(i0,1));
   const coeff=[0,1,2].map(i=>{
     for(let t=1;t<p;t++)if(ord2(times(B,U(i,t))))return m(-inv(t));
     return 0;
   });
   const [c,b,s]=coeff, a=m((1+s-b+c)*inv(2)),d=m(1-a);
   return i0<0?[a,b,c,d]:times([a,b,c,d],U(i0,-1));
 };
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){
  const A=[a,b,c,d];
  if(A.find(Boolean)!==1||m(a*d-b*c)===0)continue;
  if(norm(reconstruct(A))!==norm(A))throw Error([p,A]);
 }
}
~~~
