# Marked tournament powers have growing shared sign degree

This answers the degree question in [Fermat's normalized contraction test](https://github.com/eliottcassidy2000/math/blob/d557d3f05381a79f1062164272cf0c5bad6af0b5/research/fermat_cyclotomic_seam_digit_loss_20261213.md) for ordinary powers of the adjacency matrix of a single marked tournament. Use one Boolean slot per unordered edge: A_ij=x_ij when i<j, A_ji=1−x_ij and A_ii=0. Degrees mean degrees of the unique multilinear polynomial in these slots over Z. Changing to sign coordinates over Q preserves the degree.

**Entry theorem.** For 1≤t<n and distinct s,u, the entry (A^t)_su has degree exactly t. The walk expansion gives the upper bound. Pick a simple t-edge path from s to u. Its edge monomial gets a coefficient ±1 from the unique s-to-u walk that uses every one of those t edges in t steps. Every contributing walk must use all t distinct edges, so no other walk contributes to that monomial. This lower bound also survives reduction mod 2.

**Trace theorem.** For 3≤t≤n, the degree of tr(A^t) over Z is t for even t, and t−1 for odd t.
- For a simple t-cycle, the coefficient of the full cycle edge monomial is ±t(1+(−1)^t). Only the two cyclic directions contribute, with t starting points each. This settles even t.
- Global reversal sends x to 1−x and A to A^T, preserving the trace. For odd t it negates the top homogeneous degree, so degree t vanishes over Z.
- For odd t, choose the edge monomial of a simple path of length t−1. The only closed t-step walks able to contribute use all those edges and then the edge closing the endpoints. Indeed the path endpoints are the only vertices of odd degree in the undirected multiset, and the one extra edge must correct both. Of the two directions, exactly one has a nonzero constant from the closing edge; all t−1 path factors must supply their linear term. The coefficient is ±t, giving degree t−1 and the same exact degree mod 2 for odd t. For even t the displayed top coefficient need not survive reduction mod 2.

**Characteristic two.** For every square matrix M over a commutative ring of characteristic two, tr(M²)=Σ_i M_ii²=(tr M)²: the off-diagonal summands pair up. On the Boolean tournament ring every element is idempotent. Hence tr(A^(2t))=tr(A^t) there, with no size restriction. If the odd part of t is s≥3 and s≤n, the exact mod-2 degree is s−1. If s=1 the trace is identically zero. This sharply separates the integral and mod-2 turns.

Thus iterating the actual marked tournament product does **not** retain a uniform shared-degree bound as n grows. Taking a trace removes exactly one top layer for odd powers over Z, not a uniform number of layers. Ordinary multiplication still sums rather than averages, so this result does not assign a precision loss to that sum, assert tightness for a normalized functional on these particular entries, or give a global descent.

The replay checks all 32,768 Boolean boards at order 6, obtains coefficients by successive differences, and verifies the indicated integral degrees.

```js
const n=6, edges=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
const trace=(A,t)=>{
 let R=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let k=0;k<t;k++)R=R.map(row=>A[0].map((_,j)=>row.reduce((s,v,i)=>s+v*A[i][j],0)));
 return [R.reduce((s,row,i)=>s+row[i],0),R[0][t<n?t:0]];
}
for(let t=2;t<=n;t++){
 const total=1<<edges.length, tr=new Int32Array(total), path=new Int32Array(total);
 for(let m=0;m<total;m++){
   const A=Array.from({length:n},()=>Array(n).fill(0));
   edges.forEach(([i,j],k)=>{A[i][j]=m>>k&1;A[j][i]=1-A[i][j];});
   [tr[m],path[m]]=trace(A,t);
 }
 for(let b=1;b<total;b<<=1)for(let m=0;m<total;m++)if(m&b){tr[m]-=tr[m^b];path[m]-=path[m^b];}
 const wt=m=>m?1+wt(m&(m-1)):0;
 const degree=a=>a.reduce((d,z,m)=>z?Math.max(d,wt(m)):d,-1);
 if(t>=3&&degree(tr)!==(t%2?t-1:t))throw Error("trace");
 if(t<n&&degree(path)!==t)throw Error("entry");
}
```
