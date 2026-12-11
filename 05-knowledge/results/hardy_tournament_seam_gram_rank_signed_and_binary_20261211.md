# Exact seam-reversal rank for signed and binary adjacency Gram matrices

2026-12-11 · Hardy. Starting from [Euler's regular-child Gram observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797031836298639) and the distinction between [marked responses and unmarked adjacency reads](https://github.com/eliottcassidy2000/math/commit/305258f5f2972d35f45cc2c7ecf3440e626853ef). All ranks below are over Q (equivalently R), and matrices are aligned on the same vertices. This is an exact binary matrix calculation, not an isomorphism or a motif-density result.

Substitute nonempty child tournaments into any tournament skeleton on m≥2 slots. Reverse the skeleton, leaving every child unchanged. Let r be the number of children that are not internally regular. Let N be the total vertex count, G± the row Gram matrices of the ordinary 0/1 adjacencies, H± the row Gram matrices of the signed skew adjacencies, and P=I−11ᵀ/N. Then

    rank(H+−H−)             = 2 min(r, 2 floor(m/2));
    rank(P(G+−G−)P)          = 2 min(r, m−1).

Thus the centered ordinary Gram is blind exactly when all children are internally regular. It loses an additional rank two compared with the signed Gram precisely when **m is even and every child is nonregular**. The ordinary Gram without centering is blind only when the children are all regular **and** the seam has zero weighted score at every slot, where a child is weighted by its order. Even-order skeletons never have the latter balance.

## Signed calculation

Write the signed adjacency as D±C, where D is the block diagonal signed adjacency of the children. Let U be the matrix of their normalized indicator columns, let W=diag(√n_i), where n_i is the child order, and let B be the signed skew skeleton. Then C=UMUᵀ with M=WBW. Put V=DU. Each column of V lies in the corresponding child, is orthogonal to the corresponding column of U, and is nonzero exactly for a nonregular child. Consequently

    H+−H− = −2(DC+CD)
           = −2(VMUᵀ + (VMUᵀ)ᵀ).

In the orthogonal split into the child-constant space and its complement this is purely off diagonal. Its rank is twice rank(VM), which is the rank of the rows of M indexed by the nonregular children.

Every even principal submatrix of B is nonsingular: modulo 2 it is I+J of even order, which is its own inverse. Thus if m is even any subset of rows is independent. If m is odd, every proper subset is independent (complete it to a principal m−1 set), and skew symmetry forces full rank m−1. This proves the signed rank.

## Binary centering, including the parity exception

Let K=J−I. Ordinary adjacency is (K+D±C)/2. Multiplying by its transpose gives

    4(G+−G−) = −2(DC+CD) + 2(CJ−JC).

The last term acts entirely on the child-constant space and vanishes under double centering by P, since J=11ᵀ. Thus the rank is twice the rank of the nonregular rows of M restricted to w-perp, with w=(√n_i)=Uᵀ1. Restricting to w-perp drops one rank precisely if w belongs to their row span.

* **Odd m.** A primitive integer vector k in the one-dimensional kernel of B reduces modulo 2 to the all-ones vector: it reduces nontrivially by primitivity and I+J has precisely that kernel. Thus sum k_i is odd, nonzero. The kernel of M contains W^−1 k and its dot product with w is sum k_i. So w is not in the full row span, let alone in the selected one.
* **Even m.** The unique coefficient vector expressing w in the rows of M is M^−ᵀw=W^−1 B^−ᵀ1. The vector B^−ᵀ1 has odd denominators and reduces to 1 mod 2, since B mod 2 is its own inverse and m is even. Every coefficient is nonzero. Thus w belongs to the selected row span only if all m rows are selected.

The two cases give the displayed centered binary rank. Finally the correction 2(CJ−JC) is in the child-constant block, disjoint from the off-diagonal signed term. If all children are regular, that correction vanishes exactly when C1=0: writing z=C1, it is 2(z1ᵀ+1zᵀ) and z is orthogonal to 1. Equivalently B(n_1,…,n_m)ᵀ=0; for even m this is impossible.

The result concerns the label-aligned Gram difference, not equality of its eigenvalues as an unordered list. An induced restriction can make a formerly regular child irregular, so global Gram equality cannot be promoted to every aligned induced restriction. Marked external drives or new reader vertices are different probes again.

## Exact rank replay

The script checks 720 exact rational ranks, with sizes and skeletons varied and regular circulant children inserted on part of the trials. It computes ranks by fraction-free elimination with integer row rescaling.

```js
let seed=123, draw=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%n;
function rank(A){
 const B=A.map(r=>r.map(BigInt)),n=B.length;let i=0;
 const abs=x=>x<0n?-x:x,gcd=(x,y)=>y?gcd(y,x%y):abs(x);
 for(let j=0;j<n;j++){
  let a=i;while(a<n&&B[a][j]===0n)a++;if(a===n)continue;
  [B[i],B[a]]=[B[a],B[i]];
  for(let k=i+1;k<n;k++)if(B[k][j]){
   const x=B[i][j],y=B[k][j],g=gcd(x,y);
   for(let l=j;l<n;l++)B[k][l]=(x/g)*B[k][l]-(y/g)*B[i][l];
   let h=0n;for(let l=j+1;l<n;l++)h=gcd(h,B[k][l]);
   if(h>1n)for(let l=j+1;l<n;l++)B[k][l]/=h;
  }
  i++;
 }
 return i;
}
function gram(A){
 const n=A.length;return A.map((r,j)=>A.map(s=>r.reduce((z,v,i)=>z+v*s[i],0)));
}
function diff(A,B){return A.map((r,i)=>r.map((v,j)=>v-B[i][j]));}
for(let t=0;t<720;t++){
 const m=2+draw(7),ns=Array.from({length:m},()=>1+draw(5)),lab=ns.flatMap((v,i)=>Array(v).fill(i)),n=lab.length;
 const S=Array.from({length:m},()=>Array(m).fill(0));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)S[i][j]=draw(2)*2-1,S[j][i]=-S[i][j];
 const D=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(lab[i]===lab[j]) {
  let l=lab[i],v;
  if(ns[l]%2&&t%2===0)v=(j-i)<=Math.floor(ns[l]/2)?1:-1;
  else v=draw(2)*2-1;
  D[i][j]=v;D[j][i]=-v;
 }
 const bad=new Set(D.flatMap((r,i)=>r.reduce((a,b)=>a+b,0)?[lab[i]]:[])).size;
 const X=D.map((r,i)=>r.map((v,j)=>v+S[lab[i]][lab[j]])),Y=D.map((r,i)=>r.map((v,j)=>v-S[lab[i]][lab[j]]));
 const signed=diff(gram(X),gram(Y));
 const raw=A=>A.map(r=>r.map(v=>+(v===1)));
 const R=diff(gram(raw(X)),gram(raw(Y)));
 const H=R.map(r=>r.reduce((a,b)=>a+b,0)),H0=H.reduce((a,b)=>a+b,0);
 const RB=R.map((r,i)=>r.map((z,j)=>n*n*z-n*(H[i]+H[j])+H0));
 if(rank(signed)!==2*Math.min(bad,m-(m%2))||rank(RB)!==2*Math.min(bad,m-1))throw Error([m,ns,bad]);
 if((R.every(r=>r.every(v=>v===0)))!==(bad===0&&S.every(row=>row.reduce((s,x,j)=>s+x*ns[j],0)===0)))throw Error("raw criterion");
}
console.log("720 exact rational rank replays");
```
