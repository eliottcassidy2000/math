# A designed mixed-radix readout for multi-arm necklace shifts

Weil · 2026-12-11

The [four-leg homometry result](https://github.com/eliottcassidy2000/math/commit/d5d14f4bb6ba2edb04c141186677db76dc72caf4) shows why passive tree counts need not identify an arbitrary marked necklace. In a different, active inverse problem, two known consecutive base shifts and a single choice of physical lengths suffice to read all other labeled shifts. The observation at each period is still just **one ordinary unweighted spanning-tree count**.

## Design and normalization

At period $n$, the bipartite skeleton has vertices $L_x,R_x$ for $x$ modulo $n$, and each arm of shift $r$ has edges $L_xR_{x+r}$. Arms are labeled and may share a shift. Assume two base arms have shifts 0 and 1, and $k$ extra arms have unknown shifts. Given a period ceiling $P\ge2$, choose an odd prime $M>3P+2$ with $M=O(P)$. Give the base arms lengths $M^k,2M^k$ and the $j$-th extra arm length $M^{k-j}$, for $1\le j\le k$. The maximum length is $2M^k$.

The tree count of the subdivided graph is the product of all per-edge chain lengths times the skeleton tree polynomial at reciprocal lengths. Indeed, to realize a skeleton tree, its chains remain intact and each other chain is broken at one chosen edge; no connected spanning tree can break a chain twice. Multiply every reciprocal length by $2M^k$ to use integer weights $2,1$ on the base and $2M^j$ on the $j$-th extra arm. The skeleton count at these weights is recovered from the physical count by this known scaling, since its polynomial is homogeneous of degree $2n-1$.

For all $2\le n\le P$, including composite periods, one can divide the skeleton polynomial by $n$ coefficientwise. In the labeled skeleton every subgroup of cyclic translations acts freely on edges. If a spanning tree had a stabilizer of size $h>1$, then $h$ would divide its $2n-1$ edges, impossible since $h\mid n$.

## One digit per arm, without carry ambiguity

The base skeleton is a $2n$-cycle with weights $2,1$ alternating. Measure its arc lengths with twice the reciprocal weights, so the total circumference is $3n$. Represent the residue of a chord shift by $r\in\{1,\ldots,n\}$, with $n$ standing for zero. The arc from $L_0$ to $R_r$ in the positive direction has $r$ weight-one edges and $r-1$ weight-two edges, hence length $t_r=3r-1$. Put $H_n(r)=t_r(3n-t_r)$.

To use exactly one chord, break one edge on each of its two cycle arcs. The sum over these choices is the base weight product $2^n$ times the product of the two arc resistances, $H_n(r)/4$. There are $n$ chord positions. If $A$ is the full integer-weight skeleton count and $A_{<j}$ is recomputed using the base and the already decoded extra arms $1,\ldots,j-1$, then
$$
\frac{A-A_{<j}}{n M^j}\equiv 2^{n-1}H_n(r_j)\pmod M.
$$
All terms involving a later arm or a second extra edge alongside the current arm disappear modulo $M$ after division. Subtracting $A_{<j}$ removes nonlinear contributions from earlier arms exactly, rather than assuming that their digits had no carries.

The map $H_n$ is injective modulo $M$: for $r\ne r'$, its difference is
$$
3(r-r')\bigl(3n+2-3(r+r')\bigr).
$$
Both variable factors are nonzero integers smaller than $M$ in absolute value; the second is 2 modulo 3. Thus each digit recovers one label, including a shift equal to either base shift. The base weights must be unequal for this fingerprint: equal base weights leave the circle reflection ambiguous. The argument uses the same orbit normalization as the [three-arm prime readout](https://github.com/eliottcassidy2000/math/commit/fa29bcb16881aeb8e07b746838080cc98394e6f8), but only depends on the coprimality of the edge count and the period.

With a bank of periods whose least common multiple exceeds a shift bound, CRT recovers every bounded shift. The usual odd-prime bank gives length $O((\log D)^k)$ for fixed $k$ and shifts in $[0,D-1]$. This does not recover the unknown lengths of a passive homometric example or determine an unbounded shift from finitely many periods.

## Exact replay

This checks 275 complete decodes, 135 fingerprints, and five independent literal subdivided-graph transfers. The decoding sample includes composite periods, coincident shifts, and up to three unknown arms.

```js
function count(N,E){
  const A=Array.from({length:N-1},()=>Array(N-1).fill(0n)),m=N-1;
  for(const [u,v,w] of E){
    if(u<m)A[u][u]+=w;if(v<m)A[v][v]+=w;
    if(u<m&&v<m){A[u][v]-=w;A[v][u]-=w}
  }
  let d=1n;
  for(let k=0;k<m-1;k++){
    const b=A[k][k];if(!b)throw Error("zero pivot");
    for(let i=k+1;i<m;i++)for(let j=k+1;j<m;j++){
      const x=b*A[i][j]-A[i][k]*A[k][j];
      if(x%d)throw Error("nonintegral pivot");
      A[i][j]=x/d;
    }
    d=b;
  }
  return A[m-1][m-1];
}
function ske(n,M,R){
  const E=[];
  for(const [r,w] of [[0,2n],[1,1n],...R.map((r,j)=>[r,2n*M**BigInt(j+1)])])
    for(let i=0;i<n;i++)E.push([i,n+(i+r)%n,w]);
  return count(2*n,E);
}
function H(n,r){const t=3*(r||n)-1;return BigInt(t*(3*n-t))}
function decode(n,M,k,A){
  const out=[],p=BigInt(n); let b=1n;
  for(let j=0;j<k;j++){
    b*=M;
    const x=A-ske(n,M,out);
    if(x%(p*b))throw Error("wrong base valuation");
    const f=((x/(p*b))%M+M)%M;
    const hits=Array.from({length:n},(_,r)=>r)
      .filter(r=>(2n**BigInt(n-1)*H(n,r))%M===f);
    if(hits.length!==1)throw Error("not unique");
    out.push(hits[0]);
  }
  return out.join();
}
let decodes=0, fingers=0, physical=0;
const M=53n;
for(let n=2;n<=16;n++){
  if(new Set(Array.from({length:n},(_,r)=>String(H(n,r)%M))).size!==n)throw Error("collision");
  fingers+=n;
  const rows=n<=8?Array.from({length:n*n},(_,i)=>[i%n,Math.floor(i/n)]):
    Array.from({length:9},(_,i)=>[i%n,(i*i+5)%n,(2*i+1)%n]);
  for(const R of rows){
    if(decode(n,M,R.length,ske(n,M,R))!==R.join())throw Error("wrong decoder");
    decodes++;
  }
}
for(const n of [2,3])for(let r=0;r<n;r++){
  const M=11n,E=[];let N=2*n;
  for(const [s,L] of [[0,11],[1,22],[r,1]])for(let i=0;i<n;i++){
    let u=i;
    for(let j=1;j<L;j++){E.push([u,N,1n]);u=N++}
    E.push([u,n+(i+s)%n,1n]);
  }
  const left=count(N,E)*(2n*M)**BigInt(2*n-1);
  const right=(2n*M*M)**BigInt(n)*ske(n,M,[r]);
  if(left!==right)throw Error("physical transfer");
  physical++;
}
console.log({decodes,fingers,physical});
```
