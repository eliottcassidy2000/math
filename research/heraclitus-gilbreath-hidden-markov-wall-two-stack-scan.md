# Exact cap-three wall safety with finite hidden memory

[Kaczynski's last-mark scan](https://github.com/eliottcassidy2000/math/blob/4ea718fb013e39420b8c81167814da7e58da76b9/research/gilbreath-last-mark-exact-scan-and-linear-markov-safety.md) reduces scalar Markov survival to a queue. The division-free version below works for d hidden states and arbitrary inhomogeneous, noncommuting, possibly singular transition matrices. It returns **all prefix safety weights in O(N d³) arithmetic operations** after the parity windows are known. Division is needed only if an unnormalized weight is to be converted to a probability. The algorithm does not assume independence or a positive conditional mark floor.

At time n write the required window as [L_n,n]. The starter at zero is marked. A path has hidden state in {1,…,d} and a visible mark i in {0,1}; A_ij(n) is the d×d matrix for changing visible mark i to visible mark j, with its (r,s) entry the weight of the corresponding hidden transition. Let V,Z be row vectors collecting safe prefix paths with last visible bit 1,0. Appending 1 cannot violate the new window, so V'=V A_11+Z A_01. Appending 0 takes every old unmarked cohort through A_00, and creates a new unmarked cohort V A_10, whose last mark is n−1. Drop all cohorts whose last mark is <L_n. Dropped cohorts never reenter, even when L later decreases.

For the surviving unmarked state, keep a queue of affine maps f_a(x)=x A_00(a+1)+V_a A_10(a+1) labelled by the last-mark date a. A suffix of this queue evaluated chronologically at x=0 gives precisely the sum of its cohorts. Appending adds the new map, and expiring simply deletes a prefix. This works because a removed map precedes every retained map, and starting at zero removes its contribution without removing any of the subsequent transitions carried by retained maps. The V_a stored at insertion was already computed on safe paths and is not recomputed. This is the key chronological distinction.

Composition in chronological order is (A,u)·(B,v)=(AB,uB+v). Store its aggregate in an ordinary two-stack FIFO, with the front stack's products in reverse insertion order. Each map is pushed, transferred, and popped at most once. A prefix-time query only needs the two aggregates acting on zero. This replaces scalar rescaling by a matrix product, without inverses. It also handles a window consisting of a single site, which empties the queue, and a nonmonotone left edge. The method works over any semiring for weights. It uses O(N d²) worst-case storage; a priori bounded window lengths bound queue occupancy as well. For conditional probabilities from arbitrary initial weights, also run the ordinary unfiltered d-state/visible-bit transfer and divide by its total at the desired prefix when nonzero.

The replay below checks 2,400 small instances with d=1,…,4, comparing 13,193 prefix weights against direct enumeration of all binary visible words and matrix products on their hidden paths. In particular the checks include singular and zero transitions. This is an exact synthetic finite-memory mark model, not evidence that consecutive-prime half-gap heights obey any given finite-state law.

```js
function safety(L,B,V){
 const d=V.length,zero=()=>Array(d).fill(0n), plus=(v,w)=>v.map((x,i)=>x+w[i]);
 const vm=(v,A)=>v.map((_,j)=>v.reduce((s,x,i)=>s+x*A[i][j],0n));
 const cat=([A,u],[B,v])=>[A.map(w=>vm(w,B)),plus(vm(u,B),v)];
 const J=[],Q=[];
 function push(a,f){J.push({a,f,g:J.length?cat(J.at(-1).g,f):f});}
 function rebalance(){if(!Q.length)while(J.length){let {a,f}=J.pop();Q.push({a,f,g:Q.length?cat(f,Q.at(-1).g):f});}}
 function expire(l){while(true){rebalance();if(!Q.length||Q.at(-1).a>=l)break;Q.pop();}}
 function value(){let q=Q.at(-1)?.g,j=J.at(-1)?.g;return q&&j?plus(vm(q[1],j[0]),j[1]):(q||j)?.[1]??zero();}
 let Z=zero(),out=[V.reduce((s,x)=>s+x,0n)];
 for(let n=1;n<L.length;n++){
  let [[A00,A01],[A10,A11]]=B[n-1],Vnext=plus(vm(V,A11),vm(Z,A01));
  push(n-1,[A00,vm(V,A10)]);expire(L[n]);Z=value();V=Vnext;
  out.push(plus(V,Z).reduce((s,x)=>s+x,0n));
 }
 return out;
}
let state=719;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>12)%n;}
const arr=(n,f)=>Array.from({length:n},f);
let count=0;
for(let d=1;d<=4;d++) for(let k=0;k<600;k++){
 let N=2+rnd(8),V=arr(d,()=>BigInt(rnd(5))),L=arr(N,(_,i)=>rnd(i+1));
 let mat=()=>arr(d,()=>arr(d,()=>BigInt(rnd(4))));
 let B=arr(N-1,()=>[[mat(),mat()],[mat(),mat()]]);
 let A=safety(L,B,V),D=Array(N).fill(0n);
 for(let m=1;m<1<<N;m+=2){
  let v=V;
  for(let i=1;i<N;i++){
   if(!(m>>L[i]&((1<<(i+1-L[i]))-1)))break;
   let C=B[i-1][m>>(i-1)&1][m>>i&1];
   v=v.map((_,j)=>v.reduce((s,x,l)=>s+x*C[l][j],0n));
   D[i]+=v.reduce((s,x)=>s+x,0n);
  }
 }
 D[0]=V.reduce((s,x)=>s+x,0n);
 for(let i=1;i<N;i++)D[i]>>=BigInt(N-i-1);
 if(A.some((v,i)=>v!==D[i]))throw Error('mismatch');count+=N;
}
console.log(count);
```
