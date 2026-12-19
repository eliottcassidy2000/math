# Exact Smith defects from logarithmic-dimensional cube punctures

This compresses the [linear-dimensional Boolean realization of prescribed Smith groups](https://github.com/eliottcassidy2000/math/blob/117a6a11a068ea741613a7271616499ece683770/research/euler-boolean-cube-prescribed-odd-smith-groups.md). Every integer N≥2 is the determinant of a Boolean square matrix of dimension m+2, where m is the smallest positive odd integer with F_(m+1)≥N−1 (F_1=F_2=1). One principal minor of order m+1 is 1, so the Smith list is all units followed by N. Including the origin yields a square affine cube bank with the same nonunit Smith list, in cube dimension m+2=log_phi N+O(1).

Thus a bank can fail exactly at the specified prime powers of N with one defective direction and no other loss. Direct-summing the blocks and using one common affine origin realizes any finite abelian group G in cube dimension O(log |G|). An odd-order G gives full binary rank. This is a construction, not an optimality claim.

## One DAG for all determinants up to its capacity

On vertices 0,…,m put i→j whenever i<j and their parities differ. The number of paths from 0 to i is F_i for i≥1: each ending counts sources of opposite parity, hence the previous two Fibonacci counts recur. All paths to i have length congruent to i mod 2. Add a last vertex t, and choose any subset of arcs i→t with i≥1. Let A be that directed adjacency matrix before closing the graph. U=I+A is upper unitriangular, and its inverse has entry (0,t) equal to the chosen subset sum of signed Fibonacci numbers (+F_i for odd i and −F_i for even i), by expanding (I+A)^−1. Close by adding the entry (t,0). The determinant lemma makes the new determinant 1+(U^−1)_(0,t). Deleting the last row and column leaves an upper unitriangular principal minor.

The signed subset sums fill their interval: appending ±F_i shifts the previous interval by F_i in magnitude, and this gap is at most its width plus one, since the old width is sum_(j<i) F_j. The upper endpoint at odd m is sum of F_i over odd i≤m, namely F_(m+1). Choose the subset greedily by checking membership in the unshifted interval. In the resulting Boolean square matrix B, take the origin and the row vectors of B as marked vertices. Subtract the origin row from all others in the affine presentation to get diag(1,B). The row vertices are distinct because det B is nonzero.

## Finite replay

The theorem follows from the signed path sum and unit minor above. This replay checks N=2,…,4097 independently by fraction-free integer elimination.

```js
function board(N){
 let rem = N-1n, F=[0n,1n], m=1;
 while(F[m]+F[m-1] < rem){F.push(F[m]+F[m-1]);m++;}
 if(!(m&1)){F.push(F[m]+F[m-1]);m++;}
 let lo=[0n],hi=[0n];
 for(let i=1;i<=m;i++){
  let v=(i&1?1n:-1n)*F[i];
  lo.push(lo[i-1]+(v<0n?v:0n)); hi.push(hi[i-1]+(v>0n?v:0n));
 }
 let t=m+1,A=Array.from({length:t+1},(_,i)=>Array.from({length:t+1},(_,j)=>Number(i===j)));
 for(let j=1;j<=m;j++)for(let i=0;i<j;i++)if((i^j)&1)A[i][j]=1;
 for(let i=m;i>0;i--)if(rem<lo[i-1]||rem>hi[i-1]){
  A[i][t]=1; rem-=(i&1?1n:-1n)*F[i];
 }
 if(rem!==0n)throw Error("address");
 A[t][0]=1; return A;
}
function det(x){
 const a=x.map(r=>r.map(BigInt));let D=1n;
 for(let k=0;k<a.length-1;k++){
  const q=a[k][k];
  for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)
   a[i][j]=(a[i][j]*q-a[i][k]*a[k][j])/D;
  D=q;
 }
 return a.at(-1).at(-1);
}
for(let n=2n;n<=4097n;n++){
 const a=board(n);
 if(det(a)!==n||det(a.slice(0,-1).map(r=>r.slice(0,-1)))!==1n)throw Error(String(n));
}
```

This is a statement about ordinary integer lattices, not Frobenius gluing.
