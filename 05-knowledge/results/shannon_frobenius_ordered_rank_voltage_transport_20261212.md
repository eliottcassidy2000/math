# Ordered Frobenius repair: rank is paid by the net voltage, not by every bad edge

This extends [Gauss's coherent digit Hamming repair](https://github.com/eliottcassidy2000/math/blob/84080c06c138967aac08012ca914a718bc0a6dc0/05-knowledge/results/gauss_frobenius_ordered_prefix_repair_all_depths_20261212.md). It is a finite comparison-lattice toy, not an absolute shtuka construction.

## The general lift lemma

Take two permutations A,B of a finite base with p lifts above each vertex; their lifts act by translations of the top coordinate over F_p. Denote the two increments at x by a_x and b_x, after the fixed comparison of lower labels is applied. Write D=A^(-1)B. An allowed repair changes the top label by t→t+g_x separately over each x. On a cycle C of D the relative lift's return increment is
```
q_C + sum_{x in C}(g_x − g_{Bx}),    q_C = sum_{x in C}(b_x − a_x).
```
The graph with vertices the D-cycles and an edge from [x] to [Bx] for every x has components equal to the orbits of <A,B>. The displayed corrections form its incidence map: the variable g_{Bx} has coefficient −1 at [x] and +1 at [Bx]. A spanning tree transports any charges of total zero. Hence the lift can concentrate the residual increment on exactly one D-cycle in each component with nonzero total, and remove it everywhere else.

A length-l base cycle splits into p cycles upstairs if its return increment vanishes, or one length-pl cycle if not. If rank means the rank of the permutation-matrix difference over any field, the sharp new rank is therefore
```
p · rank below + (p−1) · number of components with nonzero total increment.
```
This is exact under arbitrary top translations with the lower labeling fixed. The rank is independent of the coefficient field because the kernel of a permutation minus identity is the space of functions constant on its cycles.

## All-depth rank for the ternary clock models

Let A=(1+p)x and B=I+N as in Gauss's setup; use the entire tower of digitwise translations, with zero-prefix fibers anchored so the first nonzero digit stays marked. On every stratum with valuation v and first nonzero digit i, the lower integer clock is one cycle, so the joint orbit is that stratum. Between depths h and h+1 its integer total increment is nonzero: the A-cycle grows by a factor p. The digit clock's total top increment is the sum of the previous digits, which vanishes if that digit varies freely (p is odd). When v=h−1, both increments are i instead, so they cancel, and the all-zero prefix also has zero residual. Thus the number of charged components is (p−1)(h−1). Starting at rank zero at depth two, the exact minimum is
```
R_h = p^(h−1) − p − (p−1)(h−2),   h≥2.
```
For A_+=(1+p)x+1 and B_+=I+N+e_0, there is one joint component at every level, and its charge is nonzero because the A_+-cycle always grows by p, while the total previous digit for B_+ vanishes. Starting from depth one this gives exact rank p^(h−1)−1. Gauss's transported paths achieve the same ranks: the changed support is the full lift of the changed support below within each active stratum, with one growing relative cycle per stratum. Indeed at the first moving depth its changed endpoints make one cycle; on the next lift the relative permutation is identity away from those endpoints and their total increment is nonzero, so that cycle never splits. Thus the Hamming-optimal tower can also be rank-optimal under translations.

At p=3,h=9, the linear comparison has **6,558** changed successors but rank **6,544** in this marked translation model. This is different from the free-relabeling **2,188/2,176** comparison.

## A sign changes the exact result at 27

In the affine case at p=3,h=3, top translations alone give rank 8 and nine successor changes. At depth two the field clock has three 3-cycles, each with top increment 1 around its cycle. Invert the top coordinate on one of those three field cycles and leave it unchanged on the other two. Then their signed total is 1+1−1=1, which is the integer monodromy, rather than 0. The cut-voltage equation kills every relative increment, so the depth-two relative 3-cycle now lifts to three separate 3-cycles. There are still exactly nine changed successors, but rank drops to **6**. This is minimal even among unrestricted prefix-preserving labels at 27: the depth-two rank is at least two by comparing one 9-cycle with three 3-cycles, and any lift costs at least p times that rank. Thus 27 gives a sharp one-sign distinction between a translation chart and a signed chart.

```js

'use strict';
const check=(x,m)=>{if(!x)throw Error(m)};
const A=(p,h,x,aff)=>( (p+1)*x+aff )%(p**h);
function B(p,h,x,aff){
  let value=0, weight=1, prev=aff;
  for(let j=0;j<h;j++){
    const d=x%p;x=Math.floor(x/p);
    value+=((d+prev)%p)*weight;
    prev=d;weight*=p;
  }
  return value;
}
function run(p,top,aff,variant=false){
 const mod=x=>(x%p+p)%p;let H=Array.from({length:p},(_,i)=>i);const W=[];
 for(let h=1;h<top;h++){if(aff&&p===3&&h===2&&variant){const seen=new Set(),s=Array(9).fill(1);let j=0;for(let x=0;x<9;x++)if(!seen.has(x)){let z=x;do{seen.add(z);s[z]=(j===2?2:1);z=B(3,2,z,1);}while(z!==x);j++;}var scale=s;}else{var scale=Array(p**h).fill(1);}
  const N=p**h,Q=N*p, invH=Array(N), invA=Array(N);
  for(let x=0;x<N;x++){invH[H[x]]=x;invA[A(p,h,x,aff)]=x;}
  const aa=Array.from({length:N},(_,x)=>Math.floor(A(p,h+1,x,aff)/N));
  const bb=Array.from({length:N},(_,x)=>Math.floor(B(p,h+1,H[x],aff)/N)*scale[H[x]]);
  const b=Array.from({length:N},(_,x)=>invH[B(p,h,H[x],aff)]), d=b.map(z=>invA[z]);
  const I=Array(N).fill(-1),F=[];
  for(let x=0;x<N;x++)if(I[x]===-1){let z=x,C=[],v=0;do{I[z]=F.length;C.push(z);v+=bb[z]-aa[d[z]];z=d[z];}while(z!==x);F.push({C,v:mod(v)});}
  const E=F.map(()=>[]);for(let x=0;x<N;x++){const u=I[x],v=I[b[x]];if(u!==v){E[u].push([v,b[x],-1]);E[v].push([u,b[x],1]);}}
  const seen=new Set(),g=Array(N).fill(0);let charged=0;
  for(let i=0;i<F.length;i++)if(!seen.has(i)){
   const L=[i],P=new Map([[i,null]]);seen.add(i);
   for(let k=0;k<L.length;k++)for(const [v,x,s] of E[L[k]])if(!seen.has(v)){seen.add(v);L.push(v);P.set(v,[L[k],x,-s]);}
   for(let j=L.length-1;j>=0;j--){const u=L[j],z=F[u].v,k=P.get(u);
    if(k){const [v,e,sgn]=k;g[e]=mod(-z*sgn);F[v].v=mod(F[v].v+z);}else charged+=+(z!==0);
   }
  }
  const H2=Array(Q);for(let x=0;x<N;x++)for(let t=0;t<p;t++)H2[x+N*t]=H[x]+N*mod(scale[H[x]]*(t+g[x]));H=H2;
  const I2=Array(Q),check=Array(Q);for(let x=0;x<Q;x++)I2[H[A(p,h+1,x,aff)]]=x;
  for(let x=0;x<Q;x++)check[x]=I2[B(p,h+1,H[x],aff)];
  let rank=0;const seen2=new Set();
  for(let x=0;x<Q;x++)if(!seen2.has(x)){let z=x,j=0;do{seen2.add(z);j++;z=check[z];}while(z!==x);rank+=j-1;}
  const pred=p*(N-F.length)+(p-1)*charged;
  const want=variant&&p===3&&aff&&h===2?6:aff?p**h-1:p**h-p-(p-1)*(h-1);
  if(rank!==pred||rank!==want)return {p,h,aff,charged,pred,rank,want,aa,bb,b,d,g,F,check,calc:d.map((z,x)=>z+N*mod(bb[x]+g[x]-g[b[x]]-aa[z]))};
  W.push([p,h+1,aff,rank,charged,check.filter((x,i)=>x!==i).length]);
 }return W;
}
const x=run(3,3,1,true).at(-1), y=run(3,9,0).at(-1);
if(x.join()!=="3,3,1,6,0,9"||y.join()!=="3,9,0,6544,14,6558")throw Error("special case");
for(const [p,h] of [[3,9],[5,6],[7,5]])for(const a of [0,1])if(!Array.isArray(run(p,h,a)))throw Error("rank lift");
```
