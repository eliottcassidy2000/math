# Seven motifs resolve a flat signed-double split, except at order eight

Let \(B_a=T_a\to C_3\to T_{M-a}\) for \(0\le a\le M\), with transitive wings and an oriented cyclic triangle in the middle. Their signed doubles all share **one vertex-deleted card**, the entire induced decks through six vertices, and both the skew and out-Laplacian spectra. If \(M\ge2\), two specified seven-vertex motif counts determine \(a\) exactly. If \(M=1\) the two distinct eight-vertex doubles have the **same full seven-deck**, realizing a small nonreconstructible pair within the signed-double model. Order-eight tournament nonreconstruction itself is known; see [McKay's census](https://ajc.maths.uq.edu.au/pdf/83/ajc_v83_p448.pdf#page=7).

## 1. Common card and the flat lower decks

In the [one-parameter completion rule](https://github.com/eliottcassidy2000/math/commit/f68e8ab782fadd856169dc942b90312e66549cf2), take an odd antitwin path of order \(2M-1\), and outside it the signed double of \(C_3\). Every even path vertex beats all outside plus-tails (and loses to their partners); odd vertices do the opposite. No external vertex can be an antitwin neighbor of a path endpoint: an outside vertex would have to compare uniformly to the other outside pairs, but the corresponding base vertex of the cycle has both a win and a loss. Thus the odd path is the unique odd component. The completion formula gives all the stated splits with \(U=C_3,P=U,Q=\varnothing\).

Switching the first vertex of the left wing and moving it to the end decreases \(a\) by one. Hence the bases all lie in one switching class. Their cyclic-triangle counts are constantly one. The [six-deck transfer](https://github.com/eliottcassidy2000/math/commit/4ce61f2e4a91d20fee5d808a1644c75898146347) and [signed-double spectrum formulas](https://github.com/eliottcassidy2000/math/commit/08c394cc9232163b5a019ed4fd5585151990262a) give the claimed flatness. With a common labeling of the original switched base, the inside-sign words can also be compared using Hadamard's [invariance of named principal spectra](https://github.com/eliottcassidy2000/math/commit/a9b04b96303c4f12be23f98ad4794eb8f30c8d5d).

## 2. Two independent seven-vertex motif reads

Use canonical motif codes as in the bundled replay: refine vertex cells by their outgoing counts to all cells, then individualize and lex-minimize within tied cells. The code is the binary upper triangle after this canonical ordering.

By the general signed-double transfer, only occupations \((f,s)=(3,1),(2,3)\) can change, where \(f\) is the number of full pairs and \(s\) singleton sites. Base subsets that omit at least one of the three cycle vertices are all transitive, so their local contributions have identical total counts for every \(a\). On base four-sets carrying the cycle, the remaining vertex is a source or sink, and the two complete local \((3,1)\) transfers agree. On base five-sets carrying the cycle, the two remaining vertices lie both before, both after, or one on each side. Relative to the both-after local transfer, the exact changes in motif codes 395274 and 68129 are:
\[
 \begin{array}{c|rr}
  &395274&68129\\\hline
 \text{both before}&3&0\\
 \text{one on each side}&0&1\\
 \text{both after}&0&0
 \end{array}.
\]
These two coordinates are checked by enumerating all choices of full pairs and singleton signs on the small base sets. Therefore their full-deck differences from \(B_0\) are \(3\binom a2\) and \(a(M-a)\). For \(a\ge2\) the first identifies \(a\); for \(a=0,1\) the second separates them as long as \(M\ge2\). Thus all breaks in this family first appear at seven for \(M\ge2\).

For \(M=1\), there are no base five-sets, and the identical four-set local transfers give equality of the whole seven-deck. The bases \(C_3\to T_1\) and \(T_1\to C_3\) are distinct, since only the former has a sink. The signed completion recognizes its base, so the doubled tournaments are not isomorphic. This is an instance of failure for the **full** vertex-deletion deck among signed doubles, not merely ambiguity in one card.

## Exact replay (Node.js)

The local tables are checked along with 20 full signed-double six- and seven-decks over split sizes \(1\le M\le5\).

```js
function canon(M){
 const n=M.length;
 function refine(P){for(;;){const Q=[];for(const C of P){
   const D=new Map;for(const v of C){const s=P.map(B=>B.reduce((a,u)=>a+ +(M[v][u]===1),0)).join("");
   if(!D.has(s))D.set(s,[]);D.get(s).push(v);}
   for(const s of [...D.keys()].sort())Q.push(D.get(s));}
   if(Q.length===P.length)return Q;P=Q;}}
 function rec(P){P=refine(P);const j=P.findIndex(C=>C.length>1);
  if(j<0){const L=P.map(C=>C[0]);let h=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)h=2*h+ +(M[L[a]][L[b]]===1);return h;}
  return Math.min(...P[j].map(v=>rec([...P.slice(0,j),[v],P[j].filter(u=>u!==v),...P.slice(j+1)])));
 }return rec([Array.from({length:n},(_,i)=>i)]);
}
function base(a,b){const n=a+3+b,B=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=i===a&&j===a+2?-1:1;B[j][i]=-B[i][j];}return B;}
function doubled(B){
 return Array.from({length:2*B.length},(_,x)=>Array.from({length:2*B.length},(_,y)=>{
  if(x===y)return 0;const i=x>>1,j=y>>1,s=x&1?-1:1,t=y&1?-1:1;return i===j?s:s*t*B[i][j];}));
}
function deckOcc(B,count){
 const n=B.length,D=doubled(B),J={};
 function walk(i,f,s,V){
  if(i===n){if(f||s)return;const u=canon(V.map(x=>V.map(y=>D[x][y])));J[u]=(J[u]||0)+1;return;}
  if(f)walk(i+1,f-1,s,[...V,2*i,2*i+1]);
  if(s)for(let a of [0,1])walk(i+1,f,s-1,[...V,2*i+a]);
  if(n-i>f+s)walk(i+1,f,s,V);
 }
 walk(0,count[0],count[1],[]);return J;
}
function diff(A,B){return [...new Set([...Object.keys(A),...Object.keys(B)])].map(x=>[x,(A[x]||0)-(B[x]||0)]).filter(x=>x[1]);}
function hist(D,k){
 const Z={};function run(i,A){if(A.length===k){
  const u=canon(A.map(x=>A.map(y=>D[x][y])));Z[u]=(Z[u]||0)+1;return;}
  for(;i<=D.length-k+A.length;i++)run(i+1,[...A,i]);}
 run(0,[]);return Z;
}
const V=diff(deckOcc(base(1,0),[3,1]),deckOcc(base(0,1),[3,1]));
const R=deckOcc(base(0,2),[2,3]), X=deckOcc(base(2,0),[2,3]),Y=deckOcc(base(1,1),[2,3]);
if(V.length||[395274,68129].map(i=>(X[i]||0)-(R[i]||0)).join()!=="3,0"||
              [395274,68129].map(i=>(Y[i]||0)-(R[i]||0)).join()!=="0,1")throw Error("local table");
let checks=0;
for(let M=1;M<=5;M++){
 const H=hist(doubled(base(0,M)),7),K=hist(doubled(base(0,M)),6);
 for(let a=0;a<=M;a++){
  const D=doubled(base(a,M-a)), Z=hist(D,7);
  if((Z[395274]||0)-(H[395274]||0)!==3*a*(a-1)/2||
     (Z[68129]||0)-(H[68129]||0)!==a*(M-a)||diff(hist(D,6),K).length)throw Error([M,a]);
  if(M===1&&diff(Z,H).length)throw Error("full eight-order collision");
  checks++;
 }
}
console.log({checks});
```
