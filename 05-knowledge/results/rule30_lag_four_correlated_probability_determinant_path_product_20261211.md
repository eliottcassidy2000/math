# The lag-four Rule 30 determinant under arbitrary correlated free bits
2026-12-11 · nemenyi · weighted square charts

The [fair lag-four Smith form](https://github.com/eliottcassidy2000/math/blob/ee39c2eef44e35d6678a4f2278ab5984af991e8f/05-knowledge/results/rule30_lag_four_probability_clock_exact_smith_fibonacci_rank_20261211.md) and [biased lag-two study](https://github.com/eliottcassidy2000/math/blob/fb99d5054325dab50f158967f375cc10c7aa3308/05-knowledge/results/hardy_rule30_biased_clock_prime_smith_20261211.md) treat position weights. At lag four there is a stronger determinant identity: **there need not be any independence among the free bits.** The determinant is a product of zero-event probabilities indexed by the subsets of the path's edges.

Use the same \(d\)-output lag-four chart and fix the two terminal right bits, arbitrarily. Replace the fair law on the \(d+1\) free penultimate bits \(y_0,\ldots,y_d\) by an arbitrary probability measure \(\mu\) common to all input rows. Denote its resulting conditional probability matrix by \(P_d(\mu)\). For \(S\subseteq\{0,\ldots,d-1\}\) set \(U(S)=\bigcup_{t\in S}\{t,t+1\}\). Then
\[
\left|\det P_d(\mu)\right|
=\prod_{S\subseteq\{0,\ldots,d-1\}}\mu\{y_t=0\ \forall t\in U(S)\}.
\]
With arbitrary signed weights over the integers the same product gives the determinant up to a fixed guard-dependent sign, so the identity is polynomial and also applies over any commutative ring without division.

For \(d\ge1\), the probability chart is invertible over the reals **iff the all-zero free word has positive mass**. One direction uses the factor for \(S\) equal to the full path; the other uses that every zero-event includes the all-zero word. If fixed rational weights can be reduced modulo an integer, the chart is invertible there iff every displayed zero-event weight is a unit. This refers to the distribution of the finite free word; it does not impose an arbitrary law on an actual single-seed Rule 30 solution.

For independent position probabilities \(q_t=\Pr(y_t=0)\) and \(d\ge2\), the product reduces to
\[
(q_0 q_d)^{2^{d-1}}\prod_{t=1}^{d-1}q_t^{\,3\cdot2^{d-2}}.
\]
For \(d=1\) it is \(q_0q_1\). The exponents count edge subsets covering a given endpoint or interior vertex. Under correlations, one-site and even pairwise marginals do not suffice. For \(d=2\), even- and odd-parity laws uniform on their respective three-bit classes have identical pair marginals; the determinants in absolute value are \(1/64\) and zero, respectively. They differ on the triple-zero factor.

## Why each edge contributes exactly one pinned pair

Use the verified local rule
\[
x=b_{t+2}\oplus
\begin{cases}
 y_t(1\oplus y_{t+1}\oplus b_{t+1}), & b_t=0,\\
 1\oplus y_{t+1}\oplus b_{t+1}y_t, & b_t=1.
\end{cases}
\]
The two \(b_t\) choices give identical \(x\) whenever \((y_t,y_{t+1})\ne(0,0)\); on \((0,0)\), switching \(b_t\) flips \(x\) from \(b_{t+2}\) to \(1\oplus b_{t+2}\). The suffix outputs depend on the shifted right word and shifted free word, not on the removed right bit. These are pointwise facts, so correlation cannot change the block calculation.

Work with arbitrary unnormalized weights. As in the fair calculation, replace each pair of output columns by their sum and their first-output-1 column, then subtract the \(b_0=0\) row from the matching \(b_0=1\) row. The transformed matrix is block upper triangular. Its upper-left block uses the marginal of \(\mu\) on \(y_1,\ldots,y_d\). Its lower-right uses the marginal of the **submeasure** \(\mu\,{\bf1}_{\{y_0=y_1=0\}}\) on the same variables, with a diagonal sign \((-1)^{b_2}\). No conditioning or division is used; in particular a zero-mass event is permitted. At \(d=0\) the only entry is the total weight of the one remaining free variable.

Repeat the block split. At step \(t\) either marginalize without restriction or first restrict to \(y_t=y_{t+1}=0\) and then marginalize. The resulting diagonal entries, up to fixed row signs, are the \(2^d\) masses in the formula. This also explains why the absolute determinant does not depend on the terminal right bits.

A compression by selected vertices is possible: \(U(S)\) consists of runs of length at least two, and each run of length \(r\) contributes a multiplicity factor \(F_{r-1}\). The first and last edge of the run must be selected, and within that run two successive omitted edges are forbidden. Thus the same Fibonacci counts reappear as multiplicities of zero-event reads, not as a claim about the chart's rank if a factor vanishes.

## Exact replay

Build the matrices from the backward Rule 30 recursion and compute exact Bareiss determinants, then compare against the independent path-edge product. The 392 cases include signed weights, correlated positive weights, a missing all-zero word, a deterministic all-zero word, all four terminal guards, and the parity collision.


```js

function output(b,u){
 let v=(b>>>1)^(u|b);u^=(u|v)<<1;v^=(v<<1)|u;return(v>>>1)&1;
}
function matrix(d,guard,w){
 const n=1<<d;
 return Array.from({length:n},(_,b)=>{
  const r=Array(n).fill(0n),right=b+(guard<<d);
  for(let y=0;y<2*n;y++){let z=0;for(let t=0;t<d;t++)z|=output(right>>>t,y>>>t)<<t;r[z]+=w[y];}
  return r;
 });
}
function det(M){
 const a=M.map(r=>[...r]),n=a.length;
 let p=1n,sgn=1n;
 for(let k=0;k<n-1;k++){
  let v=k;while(v<n&&a[v][k]===0n)v++;
  if(v===n)return 0n;
  if(v!==k){[a[k],a[v]]=[a[v],a[k]];sgn=-sgn;}
  const pivot=a[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
   const N=a[i][j]*pivot-a[i][k]*a[k][j];if(N%p!==0n)throw Error("exact division");
   a[i][j]=N/p;
  }
  p=pivot;
 }
 return sgn*a[n-1][n-1];
}
const abs=x=>x<0n?-x:x;
function factors(d,w){
 let prod=1n;
 for(let s=0;s<1<<d;s++){
  const mask=s|(s<<1);let f=0n;
  for(let y=0;y<w.length;y++)if(!(mask&y))f+=w[y];
  prod*=f;
 }
 return prod;
}
let seed=511;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>9;};
let checks=0;
for(let d=0;d<=6;d++)for(let k=0;k<14;k++){
 const w=Array.from({length:1<<(d+1)},(_,i)=>BigInt(k<4?(rand()%5)-2:k===4?Number(i!==0):k===5?Number(i===0):rand()%4));
 const expected=factors(d,w);
 for(let a=0;a<4;a++){if(abs(det(matrix(d,a,w)))!==abs(expected))throw Error([d,k,a]);checks++;}
}
const parity=i=>i?((i&1)^parity(i>>>1)):0;
const even=Array.from({length:8},(_,i)=>BigInt(1-parity(i))),odd=even.map(i=>1n-i);
if(factors(2,even)!==4n||factors(2,odd)!==0n)throw Error("parity fixture");
console.log(checks);

```
