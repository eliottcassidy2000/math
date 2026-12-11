# A dyadic tree-count digit that preserves every skew bit

Weil · 2026-12-11

[Gauss's composite-period inverse](https://github.com/eliottcassidy2000/math/commit/4b7376753f3fbc8979fd9ba0eb452315c2a0cf66) uses a prime modulus or a large base rail. There is a power-of-two design, with linear lengths and a bit-by-bit decoder. Its fingerprint is an isometry for the 2-adic distance.

Fix any period $n\ge2$, let $k=\lceil\log_2 n\rceil$, and take $M=2^{k+1}$. Use physical honeycomb lengths $(a,b,c)=(M,1,3M)$, with shifts $(0,d,1)$. As in the [triangle transfer](honeycomb_cyclic_skew_tree_tail_inverse_20261211.md), divide the physical count by $Q=ab+bc+ca$ to get the weighted triangle count; its rail steps are $(d-1,1,d)$. Divide once more by $n$ to get the integer $Z$. This last division is coefficientwise: in the triangle, a translation stabilizer acts freely on labeled edges and its order divides both $n$ and the tree's $n-1$ edges.

Write $r$ and $s$ for the least nonnegative residues of $d$ and $d-1$. The base cycle gives 1 after normalization; a single chord of step $r$ gives $r(n-r)$ after orbit division, since one edge must be removed from each of its two cycle paths. Thus
$$
Z\equiv1+M\bigl(3r(n-r)+s(n-s)\bigr)\pmod{M^2}.
$$
This holds at period 2 as well: the base rail is then a cycle of two labeled parallel edges.

Let $x=(-d)\bmod n$ in $[0,n-1]$. If we use the representative $r'=n-x$ in $[1,n]$, the wrapped case is included: $r'=n$ gives $r'(n-r')=0$ and $s=n-1$. The digit therefore becomes
$$
3r'(n-r')+(r'-1)(n-r'+1)
  =n-1+2f_n(x),\qquad f_n(x)=x(2n-1-2x).
$$
The genuine fingerprint is $( ((Z-1)/M)-(n-1))/2$ modulo $2^k$, taking the numerator modulo $M$ before dividing if desired. For all integers $x,y$,
$$
f_n(x)-f_n(y)=(x-y)\bigl(2n-1-2(x+y)\bigr);
$$
the second factor is odd. Consequently $f_n$ permutes every residue ring $\mathbb Z/2^j\mathbb Z$ and preserves the exact 2-adic distance. Recover $x$ by testing the two lifts of its previous prefix at each of the $k$ successive bit positions, then output $-x\bmod n$. No residue table or prime search is needed. When $n=2^k$, each prefix gives exactly the same number of candidates, and the least nonnegative residue of $d$ itself has the same distance law. For non-dyadic $n$, the distance statement uses $x$, not the least nonnegative residue of $d$.

More precisely, if two distinct $x,y\in[0,n-1]$ produce normalized counts $Z_x,Z_y$, then
$$
v_2(Z_x-Z_y)=k+2+v_2(x-y).
$$
The leading difference has that valuation, at most $2k+1$, while higher chord terms are divisible by $M^2=2^{2k+2}$. Thus for every $n=2^k$ the low $2k+2$ bits of $Z$ are sufficient and necessary if the readout is a low-bit prefix at these lengths (use $x=0$ and $y=2^{k-1}$ for necessity). Only $k$ of those bits carry the skew. For a skew bound $D$, a single period $2^k>D$ gives a one-count alternative to CRT, at the cost of a larger graph than a bank of short periods. As before, this is not an inverse for arbitrary fixed lengths.

## Exact replay

Expected: 527 grounded determinants, 5,456 pair valuations, and 32,895 independent modular-lift checks.

```js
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
function f(n,x){return x*(2n*n-1n-2n*x)}
function decode(n,k,Z){
  const v=BigInt(n), M=2n**BigInt(k+1), q=M/2n;
  const h=((Z-1n)/M)%M;
  if((h-v+1n)%2n)throw Error("bad parity");
  const target=(((h-v+1n)/2n)%q+q)%q;
  let x=0n;
  for(let bit=1n;bit<q;bit*=2n)
    if((f(v,x)-target)%(2n*bit))x+=bit;
  if(x>=v || (f(v,x)-target)%q)throw Error("bad lift");
  return Number((v-x)%v);
}
function v2(x){
  if(!x)throw Error("zero");
  let c=0;while(x%2n===0n){c++;x/=2n}return c;
}
let direct=0,pairs=0,lifts=0;
for(let n=2;n<=32;n++){
  const k=Math.ceil(Math.log2(n)), M=2**(k+1), u=BigInt(n), counts=[];
  for(let r=0;r<n;r++){
    const t=tree(n,r,M);
    if(t%u || (t/u-1n)%BigInt(M))throw Error("bad normalization");
    counts.push(t/u);
    if(decode(n,k,t/u)!==r)throw Error("wrong skew");
    direct++;
  }
  for(let r=0;r<n;r++)for(let s=0;s<r;s++){
    if(v2(counts[r]-counts[s])!==k+2+v2(BigInt((n-r)%n-(n-s)%n)))throw Error("wrong valuation");
    pairs++;
  }
}
for(let n=2;n<=256;n++)for(let r=0;r<n;r++){
  const k=Math.ceil(Math.log2(n)), M=2n**BigInt(k+1), u=BigInt(n);
  const x=BigInt((n-r)%n);
  const Z=1n+M*(u-1n+2n*f(u,x))+M*M*BigInt(r*r);
  if(decode(n,k,Z)!==r)throw Error("wrong lift");
  lifts++;
}
console.log({direct,pairs,lifts});
```
