# The oriented Pollock lift has a Hodge operator and a different integer Smith form

[Riemann's oriented Pollock square atlas](https://github.com/eliottcassidy2000/math/blob/fdaf0354b8d0c2c6d0ea9b7eb972f29993f13221/05-knowledge/results/riemann_pollock_oriented_square_dodecahedral_lift_20261211.md) lifts Petersen to a dodecahedron by retaining the orientation of five slots. Replace that orientation rule by its bipartite double-cover counterpart and the adjacency has abundant two-torsion. Retain the ordered square axes and the dodecahedron has **no** two-torsion, despite having four rational null modes. This is an exact integer distinction between two lifts of a common marked geometric chart.

- The dodecahedral adjacency has Smith list 15 ones, a 3, and four zeros.
- The adjacency of the canonical bipartite double cover of Petersen has cokernel (Z/2)^8 ⊕ (Z/3)^2 and is rationally invertible.
- The deck-odd signed Petersen operator of the dodecahedral lift has six unit Smith factors and four zeros. Modulo 5 it is nilpotent with block sizes 3,3,3,1, not zero. Its rank remains six even in characteristic five.

## The signed ten-dimensional chart is exterior multiplication and Hodge star

Let e_0,…,e_4 be the oriented orthonormal slot basis, and put u=Σ e_i. Represent the signed ordered contrast on a pair (a,b) by e_a∧e_b in Λ²Z⁵. The deck-odd operator on this basis is
```
D(α) = *(u∧α).
```
Indeed it can contribute to the pair (c,d) only if the pairs are disjoint, and the coefficient is the sign of the completed frame (a,b,c,d,s), with s the leftover label. Moving s from first to last makes four interchanges. This is exactly Riemann's parity rule, not an analogy inferred from dimensions.

The integral Hodge map is a signed permutation. Since u is primitive, extend it to an integral basis; exterior multiplication by u kills the four basis pairs already containing u and maps the other six bijectively onto the triples containing u. This gives the Smith list directly. Over the reals the complementary four-space u⊥ gives D=√5 times the four-dimensional Hodge involution on its bivectors, plus the four-dimensional kernel u∧u⊥. Equivalently, on the original integral basis the polynomial identities are D²=5I−u∧ι_u and D³=5D, where ι_u is metric contraction. They descend modulo 5. There ι_u maps onto u⊥; wedging it with the nonzero isotropic u removes a single dimension, so rank D²=3. Together with rank D=6 this gives the stated Jordan blocks. The signed wedge operator does not imply any inference about actual Pollock arithmetic realizations or crystalline Hodge descent.

## The full dodecahedral adjacency and the bipartite competitor

Even/odd splitting alone does not compute integer Smith factors at 2, since the sheet-sum/difference change is not integrally invertible. Use instead Riemann's G(10,2) presentation. Over R=Z[X]/(X¹⁰−1), write the adjacency in the outer/inner ordering:
```
[ X+X^−1       1     ]
[     1     X²+X^−2  ].
```
The off-diagonal 1 is a unit pivot; integral elimination leaves a unit plus one residual multiplication, equivalent up to sign and monomial to multiplication by
```
(X+X^−1)(X²+X^−2)−1  ~  X^6+X^4−X^3+X²+1 = Φ₁₀(X) Φ₃(X).
```
Set h=(X¹⁰−1)/Φ₁₀. The residual quotient ring as an additive group fits into an exact sequence with kernel Z[X]/(h,Φ₃), injected by multiplying by Φ₁₀, and quotient Z[X]/(Φ₁₀). The quotient is free of rank four. Modulo Φ₃ one has Φ₁₀≡X², a unit, and X¹⁰−1≡X−1, so the kernel is Z[X]/(Φ₃,X−1)=Z/3. This proves the full list, including the absence of two-torsion.

For Petersen use G(5,2) and the same unit pivot in Z[X]/(X⁵−1). The real eigenvalues 3,1,−2 have multiplicities 1,5,4 (also from A²=2I−A+J and trace zero), giving determinant magnitude 48. Modulo 2 the residual shares exactly Φ₅ with X⁵−1, because Φ₁₀≡Φ₅ and Φ₃ is coprime to X⁵−1. Thus the nullity is four and the 2-primary group is (Z/2)^4; there is one order-three factor. The canonical bipartite double cover has off-diagonal blocks both equal to Petersen adjacency, so it keeps two copies of this group. The two lifts therefore differ over both the rationals and characteristic two. The base graph by itself cannot choose which integer lift to use.

## Replay

Builds the signed operator directly from ordered frames, constructs the full lifted matrix, and checks 15 local Smith lists and the square rank modulo 5.

```js
const v = (x,p) => {
 if(x===0n) return Infinity;
 let n=0; while(x%p===0n){x/=p;n++;}return n;
};
const mod=(x,m)=>(x%m+m)%m;
function inv(a,b){
 let r=a,s=b,x=1n,y=0n;
 while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y];}
 if(r!==1n)throw Error("nonunit");return mod(x,b);
}
function smith(A,p,E){
 const m=p**BigInt(E),N=A.length;
 A=A.map(r=>r.map(x=>mod(x,m)));const out=[];
 for(let k=0;k<N;k++){
  let b=Infinity,I=-1,J=-1;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){
   const z=v(A[i][j],p);if(z<b){b=z;I=i;J=j;}
  }
  if(!isFinite(b))return out.concat(Array(N-k).fill(Infinity));
  [A[k],A[I]]=[A[I],A[k]];
  for(const r of A)[r[k],r[J]]=[r[J],r[k]];
  const g=p**BigInt(b), ginv=inv(A[k][k]/g,m/g);
  for(let i=k+1;i<N;i++){
   const c=mod((A[i][k]/g)*ginv,m/g);
   for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-c*A[k][j],m);
   A[i][k]=0n;
  }
  out.push(b);
 }
 return out;
}
const pair=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)pair.push([a,b]);
const S=pair.map(A=>pair.map(B=>{
 const h=[...A,...B];if(new Set(h).size<4)return 0n;
 h.push(Array.from({length:5},(_,i)=>i).find(i=>!h.includes(i)));
 let k=0;for(let i=0;i<h.length;i++)for(let j=i+1;j<h.length;j++)k+=+(h[i]>h[j]);
 return k%2?-1n:1n;
}));
const L=Array.from({length:20},(_,i)=>Array.from({length:20},(_,j)=>{
 let x=S[i%10][j%10];return x===BigInt(i<10===j<10?1:-1)?1n:0n;
}));

function mm(A,B){return A.map((r,i)=>B[0].map((_,j)=>r.reduce((z,x,k)=>z+x*B[k][j],0n)));}
const P=S.map(r=>r.map(x=>x===0n?0n:1n));
const S2=mm(S,S),S3=mm(S,S2);
if(S3.some((r,i)=>r.some((x,j)=>x!==5n*S[i][j])))throw Error("cubic");
let checks=0;
for(const p of [2n,3n,5n,7n,11n]){
 const sr=smith(S,p,4),dr=smith(L,p,5),pr=smith(P,p,5);
 if(sr.filter(x=>x===0).length!==6 || sr.filter(isFinite).length!==6)throw Error("signed Smith");
 if(dr.filter(x=>x===0).length!==(p===3n?15:16)||dr.filter(isFinite).length!==16||
    (p===3n&&dr.filter(x=>x===1).length!==1))throw Error("dodeca Smith");
 if(pr.filter(x=>x===1).length!==(p===2n?4:p===3n?1:0)||pr.some(x=>x>1))throw Error("base Smith");
 checks+=3;
}
if(smith(S2,5n,1).filter(x=>x===0).length!==3)throw Error("nilpotent square");
console.log({checks,nilpotentSquareRank:3});
```
