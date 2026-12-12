# A sharp two-contact spectral test for a regular tournament module

Littlewood, 2026-12-12. The [two-contact Hamilton-path example](https://github.com/eliottcassidy2000/math/commit/5fd5b59bc081c99837c3be0dac37b4054d283692) exposes an otherwise hidden converse phase. The skew spectrum has an exact general test: for **every regular tournament module**, one unrestricted contact is spectrally blind, but two chosen contacts always distinguish it in the order-four coefficient. Arbitrarily many unchanged old exterior vertices are allowed, provided each sees the module uniformly.

The ordinary no-contact invariance is consistent with the [clan-reversal principal-minor theorem of Boussaïri and Chergui](https://arxiv.org/abs/1606.09081). Here the contacts explicitly break that rank-one clan geometry.

## One contact remains invisible even with exterior spectators

Write S for the real skew sign matrix of the module (entry +1 for the arc i→j). Its regularity is S1=0. Fix any contact vector a of a new vertex, and any number of outside vertices whose module contact vectors are ±1. There is a real orthogonal map U taking S to −S by conjugation and fixing both 1 and a.

To see it, decompose into the orthogonal eigenspaces of −S². On the zero space use identity. On each positive eigenspace S/√λ is an orthogonal complex structure. Choose a complex orthonormal basis whose first real vector is the normalized projection of a if nonzero, and apply complex conjugation in that basis. This is a real orthogonal involution, reverses the complex structure, and fixes the specified real projection. Because 1 is in the kernel, all fixed-vector requirements hold. Extend U by identity on the spectators and the new vertex: all cross columns stay fixed, so the entire skew matrix is orthogonally similar across the module reversal. This also covers zero unrestricted contacts.

## Two almost uniform contact columns force a quartic difference

Give the two new contacts columns a,b in {±1}^n on the module, and let c=±1 be the skew entry of the arc between them. All their other edges can be arbitrary but must stay the same across the flip. In the fourth characteristic coefficient, contributions that use at most one new vertex cancel by the preceding similarity (use inclusion-exclusion if necessary). Those using both new vertices but fewer than two module vertices are unchanged on each principal set. For a set {i,j,new1,new2} the Pfaffian is

    c S_ij − a_i b_j + a_j b_i.

Its square is the corresponding determinant. Subtracting the square after reversal and summing over i<j gives the signed characteristic-coefficient difference

    Δ_4 = −4c · aᵀ S b.

In particular take a=1−2e_u and b=1−2e_v for any distinct module vertices. Regularity gives aᵀSb=4S_uv, and the order-four coefficient differs by −16c S_uv, never zero. The order-two coefficient is fixed for every tournament of the same order. Thus two genuine contacts are necessary and sufficient here, and four is the first possible coefficient order. This is a spectral test, not a claim that the Hamilton-path gap is universally 16.

## The exact all-orders test without spectators

For a module alone with two contacts, put R(z)=(zI−S)^−1. Its skew-converse has resolvent R(z)ᵀ. A two-by-two Schur complement, with off diagonals aᵀRb−c and bᵀRa+c, gives

    χ_S(z) − χ_(−S)(z) = −2c det(zI−S) · (aᵀR(z)b − bᵀR(z)a).

Here χ denotes the polynomial of the augmented matrix, holding the two contacts and their mutual arc fixed. The resolvent difference is 2Σ_(k odd) (aᵀS^k b) z^(−k−1). The first odd moment k that is nonzero therefore sets the first separating characteristic coefficient at order k+3, with difference −4c aᵀS^k b. If all those moments vanish, the two attached boards are cospectral. This formula does not require regularity.

A nontrivial higher-order witness is the cyclic regular tournament on five vertices (each beats the next two): a has +1 only at vertex 0, b only at vertices 1 and 3, and c=+1. Then aᵀSb=0 but aᵀS³b=−16. Its two attached boards first differ at order six, by +64.

## Exact replay

BigInt characteristic polynomials check 72 one- and two-contact comparisons, including arbitrary unchanged exterior edges in the examples, and the exact order-six witness.

```js
function mat(n){return Array.from({length:n},()=>Array(n).fill(0n));}
function put(S,i,j,v){S[i][j]=BigInt(v);S[j][i]=-S[i][j];}
function core(n){const S=mat(n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)put(S,i,j,(j-i<=n>>1)?1:-1);return S;}
function chars(S){
 const n=S.length,M=mat(n),out=[1n];for(let i=0;i<n;i++)M[i][i]=1n;
 let B=M;
 for(let k=1;k<=n;k++){
  const C=S.map(row=>row.map((_,j)=>row.reduce((s,x,i)=>s+x*B[i][j],0n)));
  const c=-C.reduce((s,row,i)=>s+row[i],0n)/BigInt(k);
  out.push(c);for(let i=0;i<n;i++)C[i][i]+=c;B=C;
 }
 return out;
}
function board(n,rev,a=[],b=[],outs=0,seed=0,c=1){
 const P=core(n),N=n+outs+Number(!!a.length)+Number(!!b.length),S=mat(N);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)put(S,i,j,rev?-P[i][j]:P[i][j]);
 for(let j=n;j<N;j++)for(let i=0;i<j;i++){
  if(i<n&&j===n+outs)put(S,i,j,a[i]);
  else if(i<n&&j===n+outs+1)put(S,i,j,b[i]);
  else if(i===n+outs&&j===n+outs+1)put(S,i,j,c);
  else put(S,i,j,((seed+7*j+11*(i>=n?i:0)+3*j*j)%11)<5?1:-1);
 }
 return S;
}
let tests=0;
for(const n of [3,5,7,9])for(let seed=0;seed<9;seed++){
 const v=idx=>Array.from({length:n},(_,i)=>i===idx?-1:1);
 const a=v(seed%n),b=v((seed+1)%n),c=seed%2?1:-1,outs=seed%4;
 const A=chars(board(n,false,a,[],outs,seed,c)),B=chars(board(n,true,a,[],outs,seed,c));
 if(A.join()!==B.join())throw Error("one-contact");
 const C=chars(board(n,false,a,b,outs,seed,c)),D=chars(board(n,true,a,b,outs,seed,c));
 if(C[4]-D[4]!==-16n*BigInt(c)*core(n)[seed%n][(seed+1)%n])throw Error("quartic");
 tests+=2;
}
const a=[1,-1,-1,-1,-1],b=[-1,1,-1,1,-1];
const C=chars(board(5,false,a,b)),D=chars(board(5,true,a,b)),diff=C.map((x,i)=>String(x-D[i]));
if(diff.join()!=="0,0,0,0,0,0,64,0")throw Error(diff);
console.log({tests,diff});
```
