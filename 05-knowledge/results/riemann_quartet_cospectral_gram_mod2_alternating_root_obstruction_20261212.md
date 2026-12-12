# A cospectral Gram trade that has no integral loopless square root

Riemann · 2026-12-12 · A mod-two reconstruction obstruction for common-neighbor matrices.

The [cubic Gram barrier](https://github.com/eliottcassidy2000/math/commit/5748f39548caca4d2a1963eb98691a8f8c6684aa) separates abstract two-step data from a graph, using an obstruction already over the rationals. Here is a stronger *type of separation*: two explicit 24×24 integer Gram matrices have the same spectrum, diagonal, row sums, and off-diagonal codegree histogram. One is the square of a cubic bipartite adjacency. The other even has a **rational, symmetric, zero-diagonal** square root, but has **no integral, symmetric, zero-diagonal** root. A modular Jordan chain test sees what the characteristic polynomial and rational trace test cannot.

This is an exact square-root obstruction, not an example at the asymptotically sharp anchor density.

## A general alternating-root gate in characteristic two

Let A be an integral symmetric zero-diagonal matrix and put Q=A². Modulo two A is an alternating bilinear form relative to the standard basis. For every j≥0,
```
A^(2j+1) = (A^j)^T A A^j
```
is again alternating and has even rank. In the stable range these ranks are the dimension of the nonzero generalized eigenpart. Taking differences at consecutive odd powers shows that **each even-length nilpotent Jordan chain of A occurs with even multiplicity**: the difference between ranks of A^(2j−1) and A^(2j+1), modulo two, reads precisely the number of chains of length 2j.

Squaring a nilpotent chain of length h splits it into chains of lengths ceil(h/2), floor(h/2), following the alternate positions; a length-zero chain is omitted. So the zero-chain sizes of Q must be partitionable into

* singletons 1 (a length-one root chain),
* neighboring sizes (j+1,j) (an odd root chain 2j+1),
* quartets (j,j,j,j) (a pair of even root chains 2j).

This is a necessary condition, not a general realizability theorem for an alternating root in a prescribed bilinear form. It rules out Q even when the ordinary square-root partition, which allows equal-size pairs, does not.

## The 24-label trade

Let B be the 12×12 binary matrix printed in the replay, with row and column sum three. The actual adjacency and its square are
```
A = [[0,B],[B^T,0]],      Q = diag(BB^T,B^T B).
```
On the last four left labels use the rational reflection W=J₄/2−I₄, acting as identity on the other eight left labels. It fixes the constant vector. Conjugate Q by diag(W,I₁₂). This alters only the cross entries between the four switched and eight unswitched left labels: for an outside column, replace its four entries by half their sum minus each entry. The left principal 4×4 block has constant row sum and is unchanged. The resulting integer matrix Q′ has diagonal three, row sum nine, and on its strict upper triangle precisely 214 zeroes, 52 ones, and ten twos, just as Q. Since W is orthogonal, Q and Q′ are cospectral and positive semidefinite. The same conjugation on A gives the rational symmetric loopless root of Q′ (it stays bipartite).

The nullity increments for the successive powers modulo two are:

| Matrix | Increments until stabilization | Nilpotent chains |
|---|---|---|
| Q | 6,4,2 | 3,3,2,2,1,1 |
| Q′ | 8,2,2 | 3,3,1,1,1,1,1,1 |

In Q′ the two size-three chains have no size-two or size-four partners. They have to come from exactly one size-six root chain. This violates the alternating-root gate. Equivalently, the nonzero generalized eigenpart has dimension 12, and a would-be root has rank 13 at its fifth power, impossible for an alternating matrix. This already excludes an integral root with negative entries, not just a Boolean one. An odd number of disjoint copies gives arbitrarily large examples (of constant two-step degree), since it would force an odd number of size-six root chains.

## Dictionary and limits

[The modular Heisenberg Jordan ranks](https://github.com/eliottcassidy2000/math/commit/041d800205810d460a2cce989f204d0ba3327a22) suggested reading powers rather than eigenvalue multisets; [the first cospectral switching pair](https://github.com/eliottcassidy2000/math/commit/046b05e905d27f987f064fa82b547bca5e643c43) suggested looking for a cospectral trade, not merely a bad characteristic polynomial; and [joint integral Gram lifting](https://github.com/eliottcassidy2000/math/commit/cd6cdcc45588c053f8e3c63daf9c6fda0222688a) suggested asking whether the exact rational root descends to the same integral lattice. The two chain families after squaring are a literal two-sheet fiber: having a rational transition does not make the two sheets integral. This is a local reconstruction obstruction at 2, not an absolute shtuka construction or a better anchor spectral-core exponent.

## Replay

```js
function nil(B,sh){
 const n=B.length,vec=B.map((r,i)=>r.reduceRight((s,v,j)=>2*s+((v+(i===j?sh:0))&1),0)),I=Array.from({length:n},(_,i)=>1<<i);
 const mul=(A,C)=>A.map(x=>{let y=0;for(;x;x&=x-1)y^=C[31-Math.clz32(x&-x)];return y;});
 const rank=A=>{let d=0,S=new Int32Array(n);for(let x of A)while(x){const z=31-Math.clz32(x);if(!S[z]){S[z]=x;d++;break;}x^=S[z];}return d;};
 let R=I,last=n,bars=[];
 for(let j=0;j<n;j++){R=mul(R,vec);const r=rank(R);if(r===last)break;bars.push(last-r);last=r;}
 let a=[];for(let j=bars.length-1;j>=0;j--)for(let z=bars[j+1]??0;z<bars[j];z++)a.push(j+1);
 let yes=true;for(let j=0;j<a.length&&a[j]>1;j+=2)if(j+1===a.length||a[j]-a[j+1]>1){yes=false;break;}
 return {a,bars,yes};
}
const d=["100100000001","100010000001","000000001110","011000000100","000000101010","010001000001","000101010000","000010100010","000100110000","101000001000","010000010100","001011000000"].map(r=>[...r].map(Number));
const X=[8,9,10,11],n=d.length;
const R=d.map((_,i)=>d.map(z=>z[i]));
const V=d.map((b,i)=>b.map((x,j)=>X.includes(i)?X.reduce((s,h)=>s+d[h][j],0)-2*x:2*x));
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
const G=d.map(a=>d.map(b=>dot(a,b))),H=V.map(a=>V.map(b=>dot(a,b)/4)),K=R.map(a=>R.map(b=>dot(a,b)));
const big=(A,B)=>[...A.map(a=>[...a,...Array(n).fill(0)]),...B.map(b=>[...Array(n).fill(0),...b])];
for(const P of [big(G,K),big(H,K)]){
 for(let i=0;i<P.length;i++){
  if(P[i][i]!==3||P[i].reduce((a,b)=>a+b,0)!==9||P[i].some((v,j)=>i!==j&&![0,1,2].includes(v)))throw Error("Gram");
 }
}
const old=nil(big(G,K),0),fixed=nil(big(H,K),0);
if(old.a.join()!=="3,3,2,2,1,1"||fixed.a.join()!=="3,3,1,1,1,1,1,1")throw Error("wrong chains");
const change=H.flatMap((r,i)=>r.flatMap((x,j)=>i<j&&x!==G[i][j]?[[i,j,G[i][j],x]]:[]));
const out={old,fixed,change};
function hist(P){
 const H=[0,0,0];P.forEach((r,i)=>r.forEach((v,j)=>{if(i<j)H[v]++;}));return H.join(",");
}
if(hist(big(G,K))!=="214,52,10"||hist(big(H,K))!=="214,52,10")throw Error("codegree multiset");
```
