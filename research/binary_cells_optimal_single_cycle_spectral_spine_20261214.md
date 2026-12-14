# One spectral coefficient per binary cell, with a sharp spine size

The [shared feedback spine](https://github.com/eliottcassidy2000/math/commit/fea85c96db945772c35762ca6c33765df300d980) keeps bands of width n for a general n-vertex resolvent. For a binary matrix itself, rather than its pre-existing walk system, there is a smaller exact representation. Arrange both shores on the *same* spine and let each bit close just one interval.

For a t×k binary array M, t,k≥1, choose s=1 or 2. Take a directed Hamilton spine on the tk+s vertices 0,…,tk+s−1, with arc h→h+1. For each M_ij=1 (0-based) insert the backward arc
```
(i+1)k+s−1 → j .
```
All such arcs go from the tail shore to the head shore. Every directed cycle uses exactly one backward arc: it must visit the boundary from k−1 to k before every backward step, and a simple cycle cannot repeat this boundary. Every cycle uses that same edge, so no determinant term can carry two nontrivial cycles. In particular, with H the binary adjacency matrix,
```
det(I−zH) = 1 − Σ_ij M_ij z^((i+1)k+s−j).
```
Indeed each backward arc together with the forward interval between its endpoints supplies exactly one cycle, with the negative sign given by its permutation sign and its chosen `−z` entries. The cycle lengths occupy s+1,…,tk+s exactly once, so the polynomial recovers every cell, even with no vertex labels at the receiver (the dimensions and degree convention suffice).

For s=1 the graph is loopless and one potential arc creates a digon. For s=2 it is an oriented simple graph, without digons. **Optimality in the one-bit coefficient class:** for a loopless directed graph the degree-1 coefficient vanishes. For an oriented graph the degree-2 coefficient also vanishes. If every other coefficient is in {0,−1}, a graph on N vertices exposes at most N−s independent binary choices. Representing all 2^(tk) input arrays then requires N≥tk+s, as attained. This does not lower-bound encodings that permit other coefficient values or read the graph itself. Nor does the oriented construction claim that the sparse graph is already a tournament: apply the marked binary-board read if a tournament realization is wanted.

This is a size-efficient *encoding*, not a claim that the unaugmented spectrum of M determines M. A more general spectrum can pack many integers into one coefficient, while the present carrier makes a one-cell edit flip exactly one named coefficient. Compare the [matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), where keeping the registration is what allows recovery and continuation. The cycle argument is integral, so the encoding also works over every field, including characteristic two.

## Replay

The directed-cycle proof is exact for all sizes. This separate Bareiss replay checks the polynomial identity at z=2 on all 1,188 combinations of the four small board shapes and both spine offsets.
```js
function det(A){const m=A.length;A=A.map(r=>r.slice());let prev=1n,sgn=1n;for(let k=0;k<m-1;k++){let s=k;while(s<m&&A[s][k]===0n)s++;if(s===m)return 0n;if(s!==k){const r=A[s];A[s]=A[k];A[k]=r;sgn=-sgn;}const d=A[k][k];for(let i=k+1;i<m;i++)for(let j=k+1;j<m;j++)A[i][j]=(d*A[i][j]-A[i][k]*A[k][j])/prev;for(let i=k+1;i<m;i++)A[i][k]=0n;prev=d;}return sgn*A[m-1][m-1];}
for(const [t,k] of [[1,1],[1,4],[2,3],[3,3]])for(const s of [1,2])for(let bits=0;bits<(1<<(t*k));bits++){
 const m=t*k+s,G=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>BigInt(j===i+1)));
 let expected=1n;
 for(let i=0;i<t;i++)for(let j=0;j<k;j++)if((bits>>(i*k+j))&1){
  const b=(i+1)*k+s-1;G[b][j]=1n;expected-=2n**BigInt(b-j+1);
 }
 if(det(G.map((row,i)=>row.map((x,j)=>BigInt(i===j)-2n*x)))!==expected)throw Error("wrong spectrum");
}
```
