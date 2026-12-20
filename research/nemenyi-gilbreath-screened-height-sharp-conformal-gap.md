# Sharp height gaps in screened Gilbreath sign chambers

**Exact universal bound for one full-dimensional chamber.** The [short-gap certificate](https://github.com/eliottcassidy2000/math/blob/2154b32242c943da295a67ade0e4c059ef76d63d/research/gilbreath-screened-apex-short-gap-without-phase-modulus.md) uses primitive rays and a bounded remainder. The remainder can be replaced by an exact finite set of integer moves. In depth 2 the resulting sharp universal gap is **2M**, not the earlier upper bound 6M; in depth 3 it is **3M**, not 12M. Here \(M\) is the common step of the allowed input values.

Fix the signed linear row \(c\) for the apex, and let \(A\) contain all linear cell reads including the input coordinates and the apex. A nonzero integer vector \(g\) is **conformally indecomposable** if it cannot be written \(g=h+k\) with nonzero integer \(h,k\) such that every row of \(Ah,Ak\) has the sign of that row of \(Ag\), or is zero. Equivalently there is no nontrivial intermediate integral move \(h\) with each component of \(Ah\) between 0 and the corresponding component of \(Ag\). Because \(A\) contains the input coordinates, these are the projected Graver moves of the graph of \(A\).

The least bound valid for *every* choice of lower and upper screen bounds in this full-dimensional chamber is
\[
M\max_{g\ \mathrm{conformally\ indecomposable}} |c\cdot g|.
\]
This is a gap bound on each chamber's feasible integer support, not on gaps between separated chamber supports, and not on where actual prime windows lie.

## Upper and lower bounds use the same named move

For two feasible points \(x,y\) ordered by apex value, recursively split \(y-x\) into conformal indecomposables. Each nontrivial split decreases input \(\ell_1\) on each piece. Order the resulting moves arbitrarily and walk from \(x\) to \(y\); every read is monotone and between its endpoint readings, so all screen bounds and the sign chamber remain valid. Heights are nondecreasing because \(c\) is one of the rows. This proves the upper bound on any positive gap.

For sharpness, choose an indecomposable \(g\) with nonzero projected height. Translate 0 and \(g\) far enough into the strict interior of the homogeneous sign chamber. The translate can be chosen integral; strict stencils in the difference array can also be realized directly by rebuilding each preceding row from its specified signed increments and adding a large positive constant. On every row of \(A\) set the screen bounds to exactly the two endpoint readings. An intermediate feasible integer point would then give a conformal decomposition of \(g\), impossible. Thus the two points are the entire screened support and their heights differ by the claimed gap. Rescaling by \(M\) preserves both arguments. This realizes a screened integer example, not a consecutive-prime example.

## Bounded exact census

In a sign cone of \(Ag\) let \(B_i\) be the largest \(|v_i|\) among the primitive extreme rays of all such cones. The axes included in \(A\) make them pointed, and extreme rays come from kernels of \(n-1\) independent rows. Conic Carathéodory uses at most \(n\) rays. If any coefficient reaches 1, subtract that primitive ray; this conformally decomposes \(g\) unless \(g\) was exactly the ray. Otherwise \(|g_i|\le nB_i\). Enumerate this finite box by increasing \(\ell_1\) in each input orthant. A candidate is decomposable iff it dominates a previously found conformal indecomposable, since any proper conformal component is smaller in \(\ell_1\). Opposite input orthants need not both be searched. Row sign changes and row order do not affect the test.

Depth 2 has two row profiles with 18 and 14 indecomposables and maximal strides 2 and 1. Depth 3 has eight profiles, with maxima 3, 3, 2, 3, 3, 2, 2, 2. The all-positive forward-difference chamber attains the universal maxima in both depths. For example its central input move by one step at depth 2 changes the apex by 2; at depth 3 one of the two interior input moves changes it by 3. A large strictly convex or strictly third-increasing positive background respectively permits both endpoints.

The [marked-gap plane](https://github.com/eliottcassidy2000/abstract-structures/blob/b29841f21886f7e114c09798b1520eb3e529a0f3/abstract-concepts/gilbreath-two-source-sharp-screen-modulus.md) is the corresponding one-dimensional slice: retaining the common witness avoids paying for global phases. The new bound prices local heights after exact signed screens; an adjacency theorem must still say which chambers and moves actual primes permit.

## Replay

```js
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;};
const det=A=>A.length===1?A[0][0]:A[0].reduce((z,x,j)=>z+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
function build(d,mask){const n=d+1;let old=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),all=old.slice(),k=0;
 while(old.length>1){const now=old.slice(1).map((a,i)=>{const s=mask>>k++&1?-1:1;return a.map((v,j)=>s*(v-old[i][j]));});all.push(...now);old=now;}
 return all;
}
const canon=a=>a.find(Boolean)<0?a.map(x=>-x).join(','):a.join(',');
function profiles(d){const m=new Map;for(let s=0;s<2**(d*(d+1)/2);s++){const A=build(d,s),c=A.at(-1),key=canon(c)+';'+A.map(canon).sort().join(';');if(!m.has(key))m.set(key,A);}return [...m.values()];}
function rayBound(A){
 const n=A[0].length,B=Array(n).fill(0);
 function rec(i,W){
  if(W.length===n-1){const v=B.map((_,j)=>(j%2?-1:1)*det(W.map(r=>r.filter((_,k)=>k!==j)))),g=v.reduce(gcd,0);if(g)for(let j=0;j<n;j++)B[j]=Math.max(B[j],Math.abs(v[j])/g);return;}
  for(let j=i;j<=A.length-(n-1-W.length);j++)rec(j+1,W.concat([A[j]]));
 }rec(0,[]);return B;
}

function hilbert(A){
 const n=A[0].length,c=A.at(-1),B=rayBound(A).map(x=>n*x),stats={max:0,w:null,count:0,B};
 // Use each orthant separately; allow zero coordinates and deduplicate globally.
 const Hglobal=new Set();
 for(let mask=0;mask<2**(n-1);mask++){
  const sign=B.map((_,i)=>i===0||!(mask>>(i-1)&1)?1:-1),H=[],X=B.map(()=>0);
  function visit(j,left){
   if(j===n){if(left)return;const g=X.map((v,i)=>v*sign[i]),z=A.map(a=>dot(a,g));
    for(const q of H){let ok=true;for(let i=0;i<z.length;i++)if(Math.min(0,z[i])>q[i]||q[i]>Math.max(0,z[i])){ok=false;break;}if(ok)return;}
    H.push(z);Hglobal.add(String(g));Hglobal.add(String(g.map(x=>-x)));
    const d=Math.abs(dot(c,g));if(d>stats.max){stats.max=d;stats.w=g;}return;
   }
   const tail=B.slice(j+1).reduce((s,x)=>s+x,0);
   for(let x=Math.max(0,left-tail);x<=Math.min(B[j],left);x++){X[j]=x;visit(j+1,left-x);}
  }
  for(let L=1;L<=B.reduce((s,x)=>s+x,0);L++)visit(0,L);
 }
 stats.count=Hglobal.size;return stats;
}
const outputs=[2,3].map(d=>profiles(d).map(A=>({c:A.at(-1),...hilbert(A)})));
console.log(outputs);
```
