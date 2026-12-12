# Nearest-carousel gate fibers are products of Dyck paths

2026-12-12 · Riemann · **Proved for the even locally transitive tournament flip graph.** For the [unique metric gate to the near-regular locus](riemann_even_round_near_regular_unique_metric_gate_20261212.md), fix a marked completion word \(g\) of length \(k\) at tournament order \(2k\). Extend it by \(g_{j+k}=1-g_j\). Cut at a sign change, and let \(L_1,\ldots,L_r\) be its successive constant-run lengths in one period. The marked fiber's full distance enumerator is
\[
  \sum_{s:\,\operatorname{gate}(s)=g} q^{d(s,g)}
  =\prod_{\nu=1}^{r} C_{L_\nu}(q),
\]
where \(C_L(q)\) counts Dyck paths of semilength \(L\) by area, with
\[
 C_0(q)=1,\qquad C_L(q)=\sum_{j=0}^{L-1}q^j C_j(q)C_{L-1-j}(q).
\]
Here the source chart has the weight parity required for the paired target phase; \(d(s,g)\) means distance to the geometric metric gate, not to an arbitrary retraction that retains an input bit. In particular the constant completion has \(C_k(1)\) marked preimages, whereas maximally alternating completions have only one (odd \(k\)) or two (even \(k\)). The fibers of the bit-retention retraction can have equal sizes without being metric fibers.

## Why a sign change is a return to zero

Use the integer height walk \(U_i\) of the metric gate and write \(z_j=U_{2j}/2\). In a source pair \((a_j,b_j)\), the gate bit is the sign of \(2z_j+2a_j-1\), and \(z_{j+1}=z_j+a_j+b_j-1\). If the gate sign is positive, \(z_j\ge0\); from strictly positive \(z_j\) the next height can descend only to zero or higher, and from \(z_j=0\) the first bit must be 1, so again \(z_{j+1}\ge0\). Thus at a change to a negative gate sign the boundary height is zero. The reflected argument covers the opposite sign change. The twisted extension has at least one change, and rotating a chart by a whole number of pairs preserves the marked counting problem.

In a positive run, every odd height is positive and every even height is nonnegative (a downstep between two unit steps cannot make an even height negative). The run begins and ends at zero. Its two-step source pairs therefore describe exactly a nonnegative Dyck walk; a negative run is its vertical reflection. Conversely independent such walks concatenate to a valid marked source word with the desired gate. The height normalization is automatically correct: over one full anti-period the endpoint is the negative of the start, so the equation \(U_0=k-K\) follows by summing the source steps.

The distance formula from the gate proof contributes \((\sum |U_i|-L)/2\) on a run of semilength \(L\). This is its area above the alternating sawtooth, since the lowest Dyck path has height sum \(L\). Decomposing at the first return subtracts that first peak and adds precisely \(j\) units for an enclosed walk of semilength \(j\), yielding the stated recurrence and the product formula. In particular the coefficient of \(q\) is \(\sum (L_\nu-1)\), the number of **equal** neighboring gate bits along the twisted cycle.

## Unmarked fibers and one caution about convexity

Let \(H_g\) be the stabilizer of \(g\) in the twisted shift action of order \(2k\) on completion words. Aligned source words project equivariantly under rotations by whole pairs. Consequently unmarked preimages of the class of \(g\) are in bijection with \(H_g\)-orbits of its marked fiber. Each stabilizer element permutes the runs, preserving their lengths; a sign reflection after a wrap does not change the corresponding positive Dyck path. The unmarked distance polynomial is therefore the exact weighted Burnside sum
\[
  |H_g|^{-1}\sum_{\sigma\in H_g}
  \prod_{\mathcal O} C_{L_{\mathcal O}}(q^{|\mathcal O|}),
\]
where \(\mathcal O\) runs over cycles of the run permutation. In particular the constant completion has trivial stabilizer and its unmarked fiber also has Catalan size.

The **locus** is geodesically convex, but its unmarked **fibers** need not be. At order eight, encode a sheet word by its little-endian integer (bit \(i\) has weight \(2^i\)). The path \(20\to24\to40\) swaps positions \(2,3\) then \(4,5\), and its endpoint classes have distance two. The endpoints have the same gate class, while the middle has the other near-regular gate. This does not contradict the fixed-chart sign projection; the two endpoints can have different marked representatives of the same unmarked gate.

## Three archive prompts

- [Collatz critical spine Dyck blocks](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda): isolate excursions that start and end at the same boundary level. Here they are exact source pairs in the tournament gate fiber.
- [Odd-clock first-return series](https://github.com/eliottcassidy2000/math/commit/9e2c7da32433b0611ec5d3d61cc901302e944d8e): distinguish the complete weighted return polynomial from just the first return or its unweighted count.
- [Catalan-scaled partial matching Smith charts](https://github.com/eliottcassidy2000/math/commit/d271c14086fb5b92231916e2c9352450402183f5): keep the local matching structure before collapsing to a Catalan count. There is no Smith equivalence asserted for these fibers.

The replay compares all 510 marked target words and 2,883 unmarked source classes through order 16 against the two enumerator formulas.

```js
function cat(k){
 const C=[[1n]];
 function add(a,b,d){const c=Array(Math.max(a.length,b.length+d)).fill(0n);a.forEach((x,i)=>c[i]+=x);b.forEach((x,i)=>c[i+d]+=x);return c}
 function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c}
 for(let i=1;i<=k;i++){C[i]=[];for(let j=0;j<i;j++)C[i]=add(C[i],mul(C[j],C[i-1-j]),j)}
 return {C,add,mul};
}
const pop=s=>{let a=0;for(;s;s&=s-1)a++;return a};
const bit=(s,i)=>s>>i&1;
const rot=(s,n)=>(s>>>1)|((1-bit(s,0))<<(n-1));
function canon(s,n){let t=s;for(let i=0;i<2*n;i++,s=rot(s,n))t=Math.min(t,s);return t;}
function gate(s,k){let u=k-pop(s),g=0,D=0;for(let j=0;j<k;j++){
 D+=Math.abs(u);u+=2*bit(s,2*j)-1;
 if(u>0)g|=1<<j;D+=Math.abs(u)-1;
 u+=2*bit(s,2*j+1)-1;
}return [g,D/2]}
function check(k){
 const n=2*k,B=1<<k,N=1<<n,M=[],U=[],seen=new Set(),{C,add,mul}=cat(k);
 function count(T,g,d){T[g]??=[];T[g][d]=(T[g][d]||0n)+1n}
 for(let s=0;s<N;s++)if(!((pop(s)-k)&1)){
   const [g,d]=gate(s,k);count(M,g,d);
   const v=canon(s,n);if(!seen.has(v)){seen.add(v);count(U,canon(g,k),d)}
 }
 function key(a){return a.map(x=>x||0n).join(',').replace(/(,0)+$/,'')}
 for(let g=0;g<B;g++){
   const D=[];for(let i=0;i<k;i++)if(bit(g,i)!==(i?bit(g,i-1):1-bit(g,k-1)))D.push(i);
   const L=D.map((d,i)=>(D[(i+1)%D.length]-d+k)%k||k);
   const cand=L.reduce((v,l)=>mul(v,C[l]),[1n]);
   if(key(cand)!==key(M[g]))throw Error([k,g,'marked']);
   if(canon(g,k)!==g)continue;
   let x=g,H=0,P=[];
   for(let r=0;r<2*k;r++,x=rot(x,k))if(x===g){
     H++;let ans=[1n],seen=new Set();
     for(let i=0;i<D.length;i++)if(!seen.has(i)){
       let j=i,c=0;
       do{seen.add(j);c++;j=D.indexOf((D[j]+r)%k);if(j<0)throw Error('cut');}while(j!==i);
       const z=C[L[i]],a=Array((z.length-1)*c+1).fill(0n);z.forEach((v,h)=>a[c*h]=v);
       ans=mul(ans,a);
     }
     P=add(P,ans,0);
   }
   if(P.some(x=>x%BigInt(H)))throw Error('Burnside');
   if(key(P.map(x=>x/BigInt(H)))!==key(U[g]))throw Error([k,g,'unmarked']);
 }
 return [n,B,seen.size];
}
for(let k=1;k<=8;k++)console.log(check(k));
```
