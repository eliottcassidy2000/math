# The signed Sunrise square splits algebraically at 3, but not orthogonally

2026-12-12 · Hardy · **Proved for the marked order.** [Hadamard's signed 2–3 square](https://github.com/eliottcassidy2000/math/blob/b8911e8228c0322a989b65d87df460342f724e53/05-knowledge/results/hadamard_sunrise_marked_isogenies_signed_two_three_square_20261212.md) and [Euler's split quaternion dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1797047248.090959) produce an exact 2×2 matrix order. There are two distinct integral questions: splitting the underlying endomorphism and splitting it by a projector self-adjoint for the product polarization. The minimum denominators in the marked order are **2** and **6** respectively. At 3 an ordinary projector is already integral; a self-adjoint one is not.

## The actual marked order

Take the direct product of the four labeled Sunrise curves indexed by the two commuting parameter moves, twisting the 3-neighbors by −3. Let U and V act by the displayed 2- and 3-isogenies between their respective neighbors, using the rational scaling on completing a double twist. Hadamard's two-return formulas and the signed mixed square give
```
U²=−2 I,   V²=3 I,   UV=−VU .
```
The four operators I,U,V,UV have distinct target factors on restriction to any one source factor, so are linearly independent. They span the integral order R=Z[U,V]. Over Q identify this algebra with M₂(Q) using
```
U = [[0,−2],[1,0]],    V = [[1,2],[1,−1]] .
```
Taking the four flattened matrices I,U,V,UV as columns gives determinant of magnitude 24 and Smith factors 1,1,2,12. Thus the embedded order has index 24 in this explicit M₂(Z); the algebra is split but its marked integral lattice is not the whole matrix lattice.

### The ordinary projector

The simple involution S=U+V has S²=I. Consequently (I±S)/2 are complementary nontrivial projectors in R[1/2], including over Z₃, with no /3 term. Denominator 2 is necessary: every element of R has even matrix trace, and a nontrivial idempotent of M₂(Q) has trace 1. The same obstruction holds over Z₂. In this statement an integral projector is an idempotent in the *displayed order*, or its indicated localization, not in an unspecified larger endomorphism ring.

At 3 the index is exactly 3. Modulo 3, U has two different eigenvalues 1 and −1, and V is a nonzero nilpotent interchanging their lines where nonzero, by the commutation sign. Exactly one of its off-diagonal entries is nonzero in that basis. The reduction of R is therefore triangular; its inverse image in M₂(Z₃) has index 3, so equals R⊗Z₃. This is a split rank-two lattice order with one preserved residue line, not a division algebra or a maximal matrix order. In particular the existence of integral projectors does not say that the two residue lines can be swapped by a unit of that order.

### The polarization changes the answer

For the product of the canonical elliptic polarizations, adjunction takes each edge to its dual isogeny. From the return signs this gives U†=−U and V†=V, and then (UV)†=UV. Equivalently the involution in the 2×2 dictionary is adjunction for diag(1,2), as direct multiplication shows. Hence every nontrivial rational self-adjoint idempotent has form
```
  e = (I + c V + d UV)/2,    3c²+6d²=1 .
```
The scalar part is fixed by trace and the identity follows by squaring, since V and UV anticommute and (UV)²=6I. Over Z₃ there is no solution with c,d integral: the left side is zero mod 3. Over Z₂ the trace argument still applies. Both obstructions are attained:
```
 e_± = (I ± (V−UV)/3)/2
```
have denominator 6 and are self-adjoint. Precisely, the least positive integer m with m e in R for some nontrivial rational idempotent is 2; if e is required self-adjoint it is 6. Self-adjointness is what makes the corresponding two marked factors orthogonal for the product polarization. These claims are deliberately restricted to R: no assertion is made about denominators in the full endomorphism ring, a saturated Tate lattice, or an absolute shtuka.

## Exact matrix replay

```js
const I=[[1,0],[0,1]],U=[[0,-2],[1,0]],V=[[1,2],[1,-1]];
const sc=(a,t)=>a.map(row=>row.map(x=>x*t));
const add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j]));
const mul=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,x,k)=>s+x*b[k][j],0)));
const eq=(a,b)=>String(a)===String(b);
const B=mul(U,V),S=add(U,V),D3=add(V,sc(B,-1));
if(!eq(mul(U,U),sc(I,-2))||!eq(mul(V,V),sc(I,3))||!eq(B,sc(mul(V,U),-1)))throw Error("relations");
if(!eq(mul(S,S),I)||!eq(mul(D3,D3),sc(I,9)))throw Error("involution");
const det=M=>M.length===1?M[0][0]:M[0].reduce((s,x,i)=>s+(-1)**i*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const comp=(M)=>[0,1,2,3].map(i=>M[i>>1][i&1]);
const A=[I,U,V,B].map(comp);
const subsets=k=>Array.from({length:16},(_,b)=>[0,1,2,3].filter(i=>b>>i&1)).filter(x=>x.length===k);
const g=[1];
for(let k=1;k<=4;k++){let d=0;for(const rows of subsets(k))for(const cols of subsets(k))d=gcd(d,det(rows.map(i=>cols.map(j=>A[i][j]))));g.push(d);}
if(g.join()!=="1,1,1,2,24"||g.slice(1).map((x,i)=>x/g[i]).join()!=="1,1,2,12")throw Error(g);
```
