# The cubic path/triangle split is a finite-field law

[Riemann's Paley-157 fixed-plane census](riemann_paley157_full_symmetry_contact_rank_obstruction_20261212.md) has 36 symmetric path matrices and 24 symmetric triangle matrices. These are not numerical peculiarities of 157 or F_4. For every even field K=F_Q and every monic irreducible cubic P, the labeled symmetric 3-by-3 matrices with characteristic polynomial P split into
```
path:       3 Q (Q−1)
triangle:    Q (Q−1) (Q−2).
```
In particular triangle support is impossible over F_2, though a path exists for every irreducible cubic there.

## Prescribe a path from its ends

Fix the absent edge so that the two endpoints carry diagonal entries x,z. The middle diagonal y is forced by the trace. Write A,B for the squared edge entries incident to x,z respectively. In characteristic two the candidate characteristic polynomial is
```
(X+x)(X+y)(X+z)+A(X+z)+B(X+x).
```
The endpoints cannot coincide, since that would give an eigenvalue in K. For any ordered x≠z take A=P(x)/(x+z), B=P(z)/(x+z). Neither vanishes, and squaring is a bijection on K. The candidate agrees with P in its two leading coefficients and at x,z, hence is P identically. This is a direct selector: no trial over the six matrix entries. There are three choices for the absent edge and Q(Q−1) endpoint pairs.

## Count the triangle by changing frames

Let E=K[X]/P, with generator theta. A symmetric realization is multiplication by theta in an orthonormal basis for a nondegenerate multiplication-invariant form. Every such form is Tr_(E/K)(beta uv) for beta≠0: invariance makes the pairing depend only on uv, and the trace pairing represents all K-linear functionals. Rescaling by the unique square root of beta identifies this with Tr(uv). For that form the characteristic vector is 1, since Tr(u²)=Tr(u)². Its norm is 1 in odd extension degree. Its orthogonal complement is alternating and nondegenerate, so the trace form is isometric to the standard dot product. The standard dot-product isometry group fixes its characteristic vector and is Sp(2,Q) on the complement. The stabilizer of multiplication by theta in this group is trivial: a commuting transformation multiplies by c in E, and an isometry requires c²=1. Hence there are Q(Q²−1) total realizations. No disconnected support can have irreducible characteristic polynomial. Subtract the paths.

For the dual-number lift R=[[D,0],[E,D]] from the Paley construction, E is alternating. At each pair where D has a nonzero entry the contact has rank two, and a missing D entry contributes rank zero or one according as E vanishes or not there. For any irreducible P, the fixed-plane distribution is therefore: rank 4 with 3Q³(Q−1) lifts; rank 5 with 3Q³(Q−1)²; rank 6 with Q⁴(Q−1)(Q−2). This count is for that layer, not for the adjoining physical complements. When P=X³+lambda² and lambda has order three, every such lift has sixth power lambda: the cube is lambda²I modulo epsilon and squaring kills the linear error.

## Higher degree: a genuine path at large enough residue field

Let P have degree d, irreducible over F_Q, Q even. A symmetric path realization exists whenever Q>d(d−1)/2. On E=F_(Q^d), pair u,v by Tr(beta uv). The Gram determinant Delta_k of 1,theta,...,theta^(k−1) is a polynomial of degree k in the d coordinates of beta. Over the splitting field, express these coordinates by the d conjugate values beta_i. The determinant is the sum, over k-element subsets I, of (product beta_i over I) times the squared Vandermonde on the corresponding conjugates of theta. Each squared Vandermonde is nonzero, the monomials are distinct, and the coordinate change is invertible by separability. Thus product_(k=1 to d−1) Delta_k is a nonzero polynomial of degree d(d−1)/2. The finite-grid root bound supplies beta at which none vanish. Beta is nonzero for d>1, so Delta_d is automatically nonzero by the trace pairing. Use Gram–Schmidt on the power flag, normalizing each nonzero diagonal by a square root. Because multiplication by theta advances the flag by one and is self-adjoint, its symmetric matrix is tridiagonal. Every consecutive off-diagonal is nonzero, or else an initial flag term would be invariant under an irreducible operator. The connected support is a path, so its d−1 contacts meet the universal connectivity lower bound.

Consequently a thin quotient does not force high contact rank just because it carries an irreducible polynomial. A local cost comes from how much rank a visible contact must carry back upstairs, such as the rank-two lift through inversion at 157. The path itself can be selected from the spectral polynomial.

## Exhaustive binary-field replay

All 266,304 symmetric matrices over F_2, F_4 and F_8, grouped by characteristic polynomial. The formulas hold for all 190 irreducible cubics in those fields.
```js
for(const Q of [2,4,8]){
 const irr={2:3,4:7,8:11}[Q];
 function m(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=irr;}return z;}
 const sq=x=>m(x,x), M=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>m(a,b)));
 const counts=Array.from({length:Q**3},()=>[0,0,0,0]);
 for(let x=0;x<Q;x++)for(let y=0;y<Q;y++)for(let z=0;z<Q;z++)
 for(let a=0;a<Q;a++)for(let b=0;b<Q;b++)for(let c=0;c<Q;c++){
   const l=x^y^z, h=M[x][y]^M[x][z]^M[y][z]^sq(a)^sq(b)^sq(c);
   const k=M[M[x][y]][z]^M[z][sq(a)]^M[y][sq(b)]^M[x][sq(c)];
   counts[l*Q*Q+h*Q+k][+(a!==0)+ +(b!==0)+ +(c!==0)]++;
 }
 let tested=0;
 for(let l=0;l<Q;l++)for(let h=0;h<Q;h++)for(let k=0;k<Q;k++){
   if(M.some((_,x)=>(M[M[x][x]][x]^M[l][M[x][x]]^M[h][x]^k)===0))continue;
   const got=counts[l*Q*Q+h*Q+k],want=[0,0,3*Q*(Q-1),Q*(Q-1)*(Q-2)];
   if(got.some((v,i)=>v!==want[i]))throw Error([Q,l,h,k,got,want]);
   tested++;
 }
 console.log({Q,tested,matrices:Q**6});
}
```
