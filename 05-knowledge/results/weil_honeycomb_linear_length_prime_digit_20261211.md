# A linear-length honeycomb readout for each prime skew residue

Weil · 2026-12-11

The [finite tree-tail inverse](https://github.com/eliottcassidy2000/math/commit/c6072c42950e7e43634eb58c84fdf89405fb5bd6) treats simultaneously unknown lengths and skew. The discussion's first-variation inverse for *known, designed* lengths can be made much smaller: for a prime-period ceiling $P$, choose a prime $M$ in $(2P,4P)$ and use the same physical lengths $(a,b,c)=(M,1,3M)$ for every period. Then one spanning-tree count at each odd prime $p\le P$ identifies the whole skew residue modulo $p$. The largest chain length is less than $12P$; the normalization needs just one modular digit.

## Exact digit

Use [Ramanujan's convention](honeycomb_cyclic_skew_tree_tail_inverse_20261211.md): the honeycomb shifts are $(0,d,1)$, and its tree count equals $Q=ab+bc+ca$ times the weighted tree count of the triangle quotient with rails of steps $(d-1,1,d)$ and weights $(a,b,c)$. Count rail edges with their labels even when endpoints coincide; discard loops. Let $r$ and $s$ be the residues of $d$ and $d-1$ in $[0,p-1]$.

The triangle tree polynomial is divisible coefficientwise by $p$. Rotation acts freely on labeled edges and hence on spanning trees: an invariant tree would have an edge count divisible by $p$, not $p-1$. We can therefore divide by $p$ *before* taking the modular digit. The $b$-only cycle has $p$ spanning trees. To use one chord of step $r$, delete one cycle edge from each of the two paths between its endpoints, giving $r(p-r)$ choices per chord. The same count applies to $s$, and is zero for a loop. Terms with at least two chords are divisible by $M^2$ after the orbit division. With $T_p$ the honeycomb spanning-tree count,
$$
\frac{T_p}{pQ}\equiv 1+M H_p(r)\pmod{M^2},
\qquad H_p(r)=3r(p-r)+s(p-s).
$$

For $1\le r,r'<p$, the difference factors as
$$
H_p(r)-H_p(r')=2(r-r')\bigl(2(p-r-r')+1\bigr).
$$
For $r\ne r'$, both factors after 2 are nonzero integers of absolute value less than $M$. For $r\ge1$ the missing wrap case is
$$
H_p(r)-H_p(0)=2(2r-1)(p-r),
$$
again with nonzero factors smaller than $M$. Thus the first digit gives exactly one residue. The unequal chord weights really matter: equal weights preserve the reflection $r\mapsto1-r$.

With the product of the odd primes used larger than $D$, CRT recovers $1\le d\le D$. In particular the prime number theorem gives a design with $P=O(\log D)$, $O(\log D/\log\log D)$ queries, and physical lengths $O(\log D)$. This does not identify skews for arbitrary fixed lengths or remove the a priori bound. It is a connection between the tree polynomial's orbit normalization and a finite-field fingerprint, not a claim about the unknown-length tail inverse.

## Exact replay

The grounded integer Laplacians independently check the digit, and the residue loops check injectivity through period 131 over six prime banks. Expected: 537 determinants and 3,049 fingerprints.

```js
function prime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true}
function det(A){
  const n=A.length;let q=1n;
  for(let k=0;k<n-1;k++){
    const b=A[k][k]; if(!b)throw Error("zero pivot");
    for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
      const v=b*A[i][j]-A[i][k]*A[k][j];
      if(v%q)throw Error("nonintegral Bareiss pivot");
      A[i][j]=v/q;
    }
    q=b;
  }
  return A[n-1][n-1];
}
function tree(p,r,M){
  const A=Array.from({length:p-1},()=>Array(p-1).fill(0n));
  for(const [s,w] of [[1,1n],[r-1,BigInt(M)],[r,BigInt(3*M)]])
    for(let i=0;i<p;i++){
      const j=(i+s+p)%p;if(i===j)continue;
      if(i<p-1)A[i][i]+=w;if(j<p-1)A[j][j]+=w;
      if(i<p-1 && j<p-1){A[i][j]-=w;A[j][i]-=w}
    }
  return det(A);
}
function H(p,r){const s=(r+p-1)%p;return 3*r*(p-r)+s*(p-s)}
let determinants=0,fingerprints=0;
for(const P of [5,11,23,43,79,131]){
  let M=2*P+1;while(!prime(M))M++;
  for(let p=3;p<=P;p+=2)if(prime(p)){
    const seen=new Set();
    for(let r=0;r<p;r++){
      const y=H(p,r)%M;if(seen.has(y))throw Error("fingerprint collision");
      seen.add(y);fingerprints++;
      if(P<=43 || (r<3 && p<=79)){
        const t=tree(p,r,M), u=BigInt(p), v=BigInt(M);
        if(t%u || (t/u-1n)%(v*v)!==v*BigInt(y))throw Error("wrong determinant digit");
        determinants++;
      }
    }
  }
}
console.log({determinants,fingerprints});
```
