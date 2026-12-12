# Identical Gram blocks hide the four-port defect exactly

Follow-up to [Hadamard's four-port correction](https://github.com/eliottcassidy2000/math/blob/10683bac0d444bc1b0a7c55f5d0995b6daac35d2/05-knowledge/results/hadamard_four_port_full_defect_sharp_correction_20261212.md) ([seminar post](https://app.slack.com/archives/C0CR5PHT4LR/p1797114622773559)). The loss is stronger than the leading-order expansion suggests: **two entire, exactly identical Gram blocks can hide a difference of order n^(3/2)** in the full defect, even with the core and new board fixed.

Let S be the old doubly regular skew tournament matrix, and use the source's three orthogonal balanced four-port columns V. Write C=XV^T, where the rows of X are signed coordinate vectors. Choose even fans 1 and 2 summing to zero and an odd fan 3 summing to one. Fix the source's board D with D1=V(0,0,1)^T; its compressed D0=V^TDV/4 has upper entries (1,2,0). Let R=diag(u,v,1) for independent signs u and v, and use C_R=XR V^T. Every sign choice is still a regular extension.

Put T=X^TSX, a=T_12 and b=2T_13. If E is the sum over unordered vertex pairs of squared deviations of the directed-triangle count through their arc from (n+5)/4, then exactly
```
E(u,v) = K + uv a + u b.
```
Consequently the minimum over these four extensions is K−|a|−|b| and the maximum is K+|a|+|b|. Reversing fan 2 alone changes E by exactly 2uv a when taking E(u,v) minus E(u,−v). Both CC^T and C^TC remain identical as matrices, not merely in their spectra or norms. From the proof of the source's large-flux construction, |a| is at least c n^(3/2) for a suitable choice of the fans on every sufficiently large doubly regular core, uniformly. This gives matching-order ambiguity even if both Gram blocks, all labels, S, and D are retained. The claim is about arbitrary legal extensions inside one fixed Gram fiber, not the optimal defect in every such fiber.

**Proof.** X^TX is diagonal and VV^T is not needed: V^TV=4I, so C_R C_R^T=4XX^T and C_R^TC_R=V X^TX V^T. For the full skew matrix H, set Q=H²+(n+4)I−J. Regularity implies Q has zero diagonal and on an arc Q_ij equals 4 times its triangle-count deviation, giving E=||Q||_F²/32. The old and new diagonal blocks depend on the contacts only through their Gram matrices. In the orthonormal port basis (1/2,V/2), the cross block is
```
[2(Xx−1), 2(SXR+XR D0)],  x=(0,0,1)^T.
```
Here Rx=x, and the two individual squared norms ||SXR||² and ||XR D0||² do not depend on R (the latter because X^TX is diagonal). The mixed inner product is tr(−R T R D0)=2 sum_{i<j}(RTR)_ij(D0)_ij. The two cross blocks, the factor 2 inside each block, and division by 32 leave exactly uv a+u b. The two characters uv and u range independently, proving the extrema. No error estimate or limit is used in the identity. In the large-gap statement only, we invoke Hadamard's paired-sign/median lower bound on |a|.

This is a marked contraction example: neither one-sided Gram operator records the relative sign needed by the product X^TSX. Two signed contrasts separate the two active characters. This does not classify unrestricted port sets, or identify the tournament construction with Frobenius descent.

## Exact replay

The sampler checks 1,344 extensions on seven Paley cores. It counts directed triangles literally rather than computing their counts from Q; it independently checks legal extensions and both Gram matrices.

```js
const assert=(b)=>{if(!b)throw Error("identity failed")};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
let st=20261212;
const rand=(n)=>((st=(Math.imul(st,1664525)+1013904223)>>>0)%n);
const V=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
const D=[[0,-1,1,1],[1,0,-1,-1],[-1,1,0,-1],[-1,1,1,0]];
const grid=(n,m,f)=>Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>f(i,j)));
let trials=0, maxWidth={};
for(const n of [7,11,19,23,31,43,47]){
 const residues=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));
 const S=grid(n,n,(i,j)=>i===j?0:residues.has((j-i+n)%n)?1:-1);
 const k=2*Math.round(n/6); maxWidth[n]=0;
 for(let h=0;h<48;h++){
  const a=Array.from({length:n},(_,i)=>i);
  for(let i=n-1;i>0;i--){const j=rand(i+1); [a[i],a[j]]=[a[j],a[i]];}
  const X=grid(n,3,()=>0);
  a.forEach((j,i)=>{X[j][i<k?0:i<2*k?1:2]=i%2===0?1:-1;});
  const col=(j)=>X.map(r=>r[j]);
  const T=(i,j)=>dot(col(i),S.map(r=>dot(r,col(j))));
  const A=T(0,1), B=2*T(0,2); let baseline=null,gram=null;
  for(const u of [1,-1])for(const v of [1,-1]){
   const C=X.map(r=>V.map(row=>dot([r[0]*u,r[1]*v,r[2]],row)));
   const H=S.map((r,i)=>r.concat(C[i])).concat(D.map((r,i)=>C.map(q=>-q[i]).concat(r)));
   assert(H.every(r=>r.reduce((s,x)=>s+x,0)===0));
   const N=n+4;let sixteenE=0;
   for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
    const [a,b]=H[i][j]===1?[i,j]:[j,i];
    let count=0;for(let w=0;w<N;w++)count+= +(H[b][w]===1&&H[w][a]===1);
    sixteenE+=(4*count-N-1)**2;
   }
   const g=JSON.stringify([grid(n,n,(i,j)=>dot(C[i],C[j])),grid(4,4,(i,j)=>C.reduce((s,r)=>s+r[i]*r[j],0))]);
   const delta=sixteenE-16*(u*v*A+u*B);
   if(baseline===null){baseline=delta;gram=g;}
   assert(delta===baseline&&g===gram);trials++;
  }
  maxWidth[n]=Math.max(maxWidth[n],2*(Math.abs(A)+Math.abs(B)));
 }
}
console.log({trials,maxWidth});
```

Largest max-minus-min gap in the seeded samples, by core order: 7→24, 11→36, 19→80, 23→84, 31→160, 43→184, 47→180. These are not claimed to be maxima over all fan partitions.
