# The nonzero Frobenius sector has exact Smith residue packets

[Weil's ordinary normal form](https://github.com/eliottcassidy2000/math/blob/11838e3d3a796efde5791d122ae8d3aac065093a/research/weil-bsd-nonzero-frobenius-sector-two-monomial-normal-form.md) replaces W(T)=(1+T)^p−1 by a unit times f(H)=pH+H^p under a formal coordinate change preserving the named H-adic ideal. This extracts the *entire* intrinsic Smith profile of the third-coordinate multiplier W(T)^j, not just its first visible precision.

Put d=p−1 and decompose the basis of Z_p[H]/(H^B) by H-degree modulo d, with Z=H^d. On residues r=0,…,d−1, f^j sends H^r Z^i to H^(r+j) Z^i(p+Z)^j. Let s=(r+j) mod d and c=(r+j−s)/d. In the target s-residue packet this adds a factor Z^c, explicitly a row shift, not a p-adic cost. The number of rows left after that shift is
```
L_r = max(0, 1+floor((B−1−r−j)/d)).
```
The input has at least L_r basis members. Its first L_r and the target rows after the shift give exactly the ordinary Toeplitz multiplier (p+Z)^j on length L_r. All remaining columns and rows are zero. Since r→s is a permutation, no other packet shares those output rows. Consequently the nonzero Smith factors of W(T)^j are precisely the union of those from the ordinary length-L_r blocks, at **all** precisions. Their number is max(B−j,0). The coordinate change and the unit in the normal form give invertible row/column operations, so this intrinsic conclusion holds in the original T-chart too. The named residue packets themselves refer to the normalized H-chart, not the original monomial basis.

Example: p=5, B=20, j=9 gives packet lengths (3,3,3,2) and Smith exponents 7 three times, 8 once, and 10 seven times. The image has length 3 modulo 5^8 and 7 modulo 5^9. The first surviving precision by a coefficient minimum alone does not deliver that second length.

This is a shifted variant of [the ramified packet split](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md). For the *full* three-divisor stencil M=U−F−f(H) the H-residue packets alone no longer split, since U and F leave the H-index unchanged whereas f raises it by one modulo d. There is a coarser exact decomposition by the total degree in U,F,H modulo d, and M^k shifts that label by k; it does not make the full three-divisor Smith matrix a direct sum of the one-variable multipliers above. This prices the ordinary third-coordinate factor of the [manuscript §15.5 comparison](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61306-L61355), not its actual mixed-family maps or the reduced endpoint embedding.

## Replay

Compute the matrix of the original W(T)^j by truncated polynomial convolution, and separately the smaller Toeplitz matrices. Exact pivot elimination modulo p^D compares 2,268 spectra; a Smith exponent at least D is represented by D.

```js
function run(){
function pow(a,n,m){let r=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)r=r*a%m;return r}
function inv(a,m){let t=0n,u=1n,b=m;a=(a%m+m)%m;while(a){let k=b/a;[t,u]=[u,t-k*u];[b,a]=[a,b-k*a];}if(b!==1n)throw Error("not a unit");return (t%m+m)%m;}
function vals(A,p,D){
 const mod=p**BigInt(D),n=A.length;
 function v(x){if(!x)return D;let z=0;while(x%p===0n){x/=p;z++}return z}
 const out=[];for(let k=0;k<n;k++){
  let d=D,ii=k,jj=k;
  for(let i=k;i<n;i++)for(let j=k;j<n;j++){let b=v(A[i][j]);if(b<d){d=b;ii=i;jj=j}}
  if(d===D){while(out.length<n)out.push(D);break}
  [A[k],A[ii]]=[A[ii],A[k]];
  for(let i=0;i<n;i++)[A[i][k],A[i][jj]]=[A[i][jj],A[i][k]];
  const P=p**BigInt(d),M=mod/P,f=inv(A[k][k]/P,M);
  for(let i=k+1;i<n;i++){
   let a=A[i][k]/P*f%M;
   for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]-a*A[k][j])%mod;
   A[i][k]=0n;
  }
  out.push(d);
 }return out;
}
const bin=(n,k)=>{if(k>n||k<0)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a};
function packet(p,B,j,D){
 const M=p**BigInt(D),d=Number(p)-1;
 const w=[...Array(B)].map((_,i)=>i?bin(Number(p),i):0n);
 let c=[...Array(B)].map((_,i)=>i===0?1n:0n);
 for(let i=0;i<j;i++)c=c.map((_,k)=>c.slice(0,k).reduce((a,b,i)=>a+b*w[k-i],0n)%M);
 const actual=vals([...Array(B)].map((_,i)=>[...Array(B)].map((_,k)=>i>=k?c[i-k]:0n)),p,D);
 const model=[];
 for(let r=0;r<d;r++){
  let L=Math.max(0,Math.floor((B-1-r-j)/d)+1);
  const z=[...Array(L)].map((_,k)=>k<=j?bin(j,k)*pow(p,BigInt(j-k),M)%M:0n);
  model.push(...vals([...Array(L)].map((_,i)=>[...Array(L)].map((_,k)=>i>=k?z[i-k]:0n)),p,D));
 }
 while(model.length<B)model.push(D);
 model.sort((a,b)=>a-b);
 if(actual.join()!==model.join())throw Error([p,B,j,D,actual,model]);
 return model;
}
let checks=0;
for(const p of [2n,3n,5n,7n])for(let B=1;B<=18;B++)for(let j=0;j<=B;j++)for(const D of [2,5,9]){packet(p,B,j,D);checks++}
let ex=packet(5n,20,9,20);if(ex.join()!=='7,7,7,8,10,10,10,10,10,10,10,20,20,20,20,20,20,20,20,20')throw Error(ex);
if(checks!==2268)throw Error(checks);
return checks;
}
run();
```
