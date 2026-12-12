# One wild Schur root linearizes its entire marked fiber

2026-12-12. **Proved integrally and at every finite depth.** [Lagrange's linear descent test](lagrange_wild_schur_nonzero_linear_descent_and_delayed_obstruction_20261212.md) answers whether the prescribed seed has a root of T−T²=Y. Once one root is found, a different linear problem parametrizes **every** root of the same seed bijectively. Its Smith factors give exact finite fiber cardinalities. This applies to the nonzero Schur branch as well as to marked projectors.

Use an invertible alternating form A, adjoint (*) relative to A, and balance vector e. Admissibility means AT is alternating **with zero diagonal**, and Te=0. Work over Z₂ or Z/2^N. Fix one admissible root T. The other admissible roots U of the same Y and the same binary seed are in bijection with the matrices Z satisfying
```
 Z≡0 mod 2,      Z* = −Z,      ZT+TZ = Z,      Ze=0.
```
The two maps are
```
 Z = (U−T)(U+T−I)^−1,
 U = (I+Z) T (I+Z)^−1.
```
Both inverse matrices here are integral units when used, including over the finite rings. This is conjugacy by a unit reducing to identity and commuting with Y and fixing e; it need not be a symplectic unit.

## Why the two maps are inverse, even modulo powers of two

Set X=U−T and L=U+T−I. L≡I mod 2, and direct use of the two quadratic equations gives
```
 LT=UL,             XT=(I−U)X,             LX=−XL.
```
Taking Z=XL⁻¹ gives (Z^*=-Z), (Ze=0) and (ZU+UZ=Z); since ZX+XZ=0, also ZT+TZ=Z. The relation X=ZL rewrites as (X(I+Z)=ZT-TZ), giving the displayed conjugacy.

Conversely suppose Z satisfies the four linear requirements and put G=I+Z. The relation ZT=(I−T)Z implies that Z commutes with (Y=T-T^2), so conjugation by G preserves the equation. It fixes e and preserves the binary seed. The only subtlety is alternation at finite depth: self-adjointness alone does not rule out a diagonal killed by 2. In fact the pulled-back form is
```
 Gᵗ A U G = A(I−Z²)T.
```
The correction (AZ²T=-Z^t A(I-T)Z) is alternating because A and AT are alternating. Therefore AU is alternating with zero diagonal. Finally (X=U−T=Z(2T-I)(I+Z)^{-1}\) satisfies (Z(U+T-I)=X): use (ZX=-XZ), which follows from the same anti-intertwining relation. This recovers the original Z without dividing by 2. Any supplementary commuting requirements on both T and U can be appended as linear commutators on Z.

## Exact counts from a second Smith form

For an integral root T, form the integral linear map on m×m matrices
```
 M_T(W) = (W*+W, WT+TW−W, We).
```
Write its rank as r over Q₂ and its nonzero Smith valuations as a₁,…,a_r. Then the number of roots with this seed modulo 2^N is
```
        2^[(N−1)(m²−r) + Σ_i min(a_i,N−1)].
```
Indeed Z=2W converts the parametrizing conditions to M_T(W)=0 modulo 2^(N−1). For a root given only modulo 2^N, the same formula works with any integral matrix lift of T, since the map is only read modulo 2^(N−1). Integrally the fiber is parametrized by the kernel lattice itself, not by the transient Smith slots. When M_T has full column rank the integral root is unique even if finite fibers are larger; when a free summand remains, the marked fiber is an actual positive-dimensional 2-adic family.

For example an idempotent splitting a four-dimensional symplectic space into two planes, with the balance vector in its kernel plane, has exactly (2^{2(N−1)}) roots of the same seed over Z/2^N at Y=0. A skew-adjoint anti-intertwiner is determined by its map from the kernel plane to the image plane; killing e leaves two free coordinates. This is a fiber count for one fixed Y, not the fraction of random targets that admit any lift or a construction of an absolute shtuka.

## Replay

Ten exhaustive four-dimensional seed/depth fixtures through mod 8 compare the entire genuine root fiber with the linear-parametric image, including the idempotent family of sizes 4 and 16. Each of the 28 roots has its inverse Cayley parameter checked directly.

```js
const n=4,I=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>+(a===b)));
const J=[[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]],neg=A=>A.map(r=>r.map(x=>-x));
const plus=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j])),scale=(k,A)=>A.map(r=>r.map(x=>k*x));
const mul=(A,B)=>A.map(r=>I.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const alt=[[1,2],[1,3],[2,3]],sym=[...alt,[1,1],[2,2],[3,3]];
const form=(k,q,p)=>{let A=scale(0,I);for(const [i,j] of p){const a=k%q;k=(k/q)|0;A[i][j]=a;A[j][i]=p===sym?a:-a;}return mul(neg(J),A);};
let seeds=0,roots=0,linear=0;
for(let N=2;N<=3;N++){
 const q=2**(N-1),m=2*q,red=A=>A.map(r=>r.map(x=>(x%m+m)%m));
 const key=A=>red(A).flat().join(","),zero=key(scale(0,I)),pol=T=>key(plus(T,neg(mul(T,T))));
 for(const T of [form(0,3,alt),form(3,3,alt),form(6,3,alt),form(25,3,alt),form(11,3,alt)]){
  const Y=pol(T),expected=new Set(),actual=new Set();
  for(let k=0;k<q**3;k++){const U=red(plus(T,scale(2,form(k,q,alt))));if(pol(U)===Y)expected.add(key(U));}
  for(let k=0;k<q**6;k++){
   const Z=red(scale(2,form(k,q,sym)));
   if(key(plus(plus(mul(Z,T),mul(T,Z)),neg(Z)))!==zero)continue;
   let H=I,p=I;for(let i=1;i<N;i++){p=red(mul(p,neg(Z)));H=red(plus(H,p));}
   const U=red(mul(mul(plus(I,Z),T),H)),u=key(U);
   if(actual.has(u)||!expected.has(u))throw Error([N,k,u]);actual.add(u);
   if(key(mul(Z,plus(plus(U,T),neg(I))))!==key(plus(U,neg(T))))throw Error("inverse");
   linear++;
  }
  if(expected.size!==actual.size)throw Error("surjectivity");if(T[1][1]===1&&T[3][3]===1&&T.flat().filter(Boolean).length===2&&actual.size!==2**(2*(N-1)))throw Error('projector fiber');roots+=actual.size;seeds++;
 }
}
console.log({seeds,roots,linear});
```
