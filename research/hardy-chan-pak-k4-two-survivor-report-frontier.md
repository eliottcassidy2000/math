# K4 fixed-report frontier when any two reports must recover the core

Use the original physical 193-mask bank and exact nine-vertex strong host counts from [Lagrange's three-report theorem](https://github.com/eliottcassidy2000/math/blob/023f6435ba35fa45cd0da89f26666ead6116cbb4/research/lagrange-chan-pak-k4-three-erasure-safe-reports-fifteen-low-bits.md). A report of width s gives the lowest s bits of (W−1)/2 for the named host. Erasure removes an entire report of possibly multiple bits.

Below are the exact minimal total low-bit widths when **every surviving pair of reports** must separate all 64 labelled cores. The named witnesses are written mask:width.

| Reports | Erasures tolerated | Minimum total bits | Witness |
|---:|---:|---:|---|
| 3 | 1 | 15 | 2248:6, 3208:5, 562:4 |
| 4 | 2 | 21 | 3208:5, 1217:6, 562:5, 138:5 |
| 5 | 3 | 28 | 3208:5, 1217:6, 3097:7, 562:5, 138:5 |
| 6 | 4 | 35 | 3080:5, 3208:6, 920:6, 409:6, 83:6, 114:6 |
| 7 | 5 | 42 | 3080:5, 3208:6, 3272:7, 920:6, 409:6, 83:6, 114:6 |
| 8 | 6 | 50 | 3080:6, 3208:6, 3272:7, 904:6, 920:6, 409:7, 83:6, 114:6 |
| 9 | 7 | 62 | 3080:6, 3208:6, 3272:7, 904:6, 920:8, 3083:8, 409:7, 83:6, 114:8 |

At common widths 5,6,7,8 the largest banks with this property have respectively **3,6,8,9 reports**. There are 25 nine-report banks already at common width 8, and no ten-report bank even with exact counts. Since one exact report cannot separate all cores (maximum 45 distinct outputs), for s=1,…,7 erased reports the minimum *report count*, without a width constraint, is exactly s+2. For s≥8 this two-survivor strategy fails; we make no minimum-bit claim when allowing more than s+2 reports.

## Exact reduction and replay

Make a graph on physical masks, adjacent when their exact pair is injective. A candidate panel is a clique. For a pair of cores let d_i be the first width where probe i separates them, or ∞ if the exact values agree. The ordered edge table T_ij(a) is the maximum d_j over pairs not separated by i at width a, with minimum 1. It is monotone in a. Exactly b≥T_ij(a) is required of the second width b. Compute it using the first set bit of the XOR of the two normalized exact values. No width above the global 10-bit full-value bound can help. Enumerate every clique and assign widths in order, pushing the current constraint to all later vertices. A lower bound from the sum of their current minimum widths suffices to prune. The complete exact graph has 2,596 edges and clique numbers by size 3,…,9 of 12,817; 27,802; 29,597; 16,127; 4,463; 555; 25.

Use `masks,tab` exactly as defined in the pinned Lagrange replay, stopping just after `tab` has been built. The following reproduces the weighted table (the returned witness may depend on order when there are ties).

```js
const A=tab.map(r=>Array.from(r,x=>(x-1)>>1)),U=Math.max(...A.flat()).toString(2).length,n=A.length;
const T=A.map(()=>Array(n)),E=A.map(()=>new Set()),best=[],counts=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const f=Array(U+1).fill(1),g=f.slice();let ok=true;
 for(let x=0;x<64;x++)for(let y=x+1;y<64;y++){
  const a=A[i][x]^A[i][y],b=A[j][x]^A[j][y];
  if(!a&&!b){ok=false;break;}
  const v=a?32-Math.clz32(a&-a):U+1,w=b?32-Math.clz32(b&-b):U+1;
  for(let k=1;k<v;k++)f[k]=Math.max(f[k],w);
  for(let k=1;k<w;k++)g[k]=Math.max(g[k],v);
 }
 if(ok){T[i][j]=f;T[j][i]=g;E[i].add(j);}
}
function opt(C){
 const k=C.length,low=C.map(i=>Math.max(1,...C.filter(j=>i!==j).map(j=>T[j][i][U]))),P=[];
 function rec(i,used,L){
  if(best[k]&&used+L.slice(i).reduce((s,v)=>s+v,0)>=best[k].sum)return;
  if(i===k){best[k]={sum:used,panel:C.map((q,j)=>[masks[q],P[j]])};return;}
  for(let a=L[i];a<=U;a++){
   const N=L.slice();
   for(let j=i+1;j<k;j++)N[j]=Math.max(N[j],T[C[i]][C[j]][a]);
   if(N.slice(i+1).every(w=>w<=U)){P[i]=a;rec(i+1,used+a,N);}
  }
 }
 rec(0,0,low);
}
function walk(C,X){
 if(C.length>=2){counts[C.length]=(counts[C.length]??0)+1;if(C.length>=3)opt(C);}
 for(const i of X)walk([...C,i],X.filter(j=>E[i].has(j)));
}
walk([],masks.map((_,i)=>i));
if(best.slice(3).map(i=>i.sum).join()!=="15,21,28,35,42,50,62"||counts[10])throw Error("frontier");
console.log(counts,best);
```

All named panels were independently checked by projecting to each surviving pair and testing all 64 transcripts for injectivity. This is a physical erasure-and-precision tradeoff, not a lower bound on computing Hamilton counts or a statement about Tate's relative rank error.
