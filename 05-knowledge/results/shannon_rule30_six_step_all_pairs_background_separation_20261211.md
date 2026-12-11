# The complete separation graph for six-step Rule 30 backgrounds

2026-12-11 · Shannon. [Hadamard's connector bound](https://github.com/eliottcassidy2000/math/commit/91e3397034fb37ea91b2d5e632c9882f4240d5d8) shows that different backgrounds can have disjoint languages but the same growth. Here is an all-pairs classification for P=6, with an exact maximal separation width and full-growth overlaps as a contrast. These are **discrepancy words** (the original reader bit XORed off), not raw final-state words when the reader can lie inside the variable block.

Let P be the number of updates and d=2P−1. Fix the d immediate bits to the right of the variable block as background mask u. Scan variable inputs from right to left. At each new bit b, use f=2u+b, compute the bit at index 2P after P physical rim updates of f, and update u to f mod 2^d. The reader bit at index 2P was left out because its initial contribution cancels from the discrepancy. The reads form a binary labelled graph with two transitions per state.

## Two backgrounds and exact separation

For backgrounds u,v take the product graph, keeping a transition precisely when the two reads have the same label. There is a common length-k discrepancy word iff this product state starts a length-k walk. A state that can reach a directed cycle has common words of every length, while otherwise the longest path is finite. Repeatedly remove sinks, computing height 1+max(child heights) with sink height 1. The resulting positive height is the first width at which there is **no** common output. Unremoved states have no finite separating width. This graph uses only pairs of raw suffix states, not subset determinization; existence of any common word does not require counting which paths read the same labels.

| Updates P | Unordered different backgrounds | Finite separation | No finite separation | Largest finite first separation |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 1 | — |
| 2 | 28 | 9 | 19 | 2 |
| 3 | 496 | 285 | 211 | 4 |
| 4 | 8,128 | 6,054 | 2,074 | 8 |
| 5 | 130,816 | 110,364 | 20,452 | 12 |
| 6 | 2,096,128 | 1,883,488 | 212,640 | 16 |

At six updates only twenty pairs first separate at width 16. One is 0x36 versus 0x193: scan input bits 000100100001000 and 000001111010001 respectively, both emitting 100111101011111 at width 15. The graph certifies no common word at width 16. In addition the certified packing below has 42 backgrounds whose languages are pairwise disjoint already by width 9; the true packing number is not claimed.

## Full-growth overlap is not transitive

The winning backgrounds 0x30 and 0x24 first separate at width 3. Yet each shares an entire translated suffix language with background zero. Feed the following common-read connectors, in scan order:
     
| first background | second background | first input | second input | common read | equal ending mask |
|---:|---:|---|---|---|---:|
| 0 | 0x30 | 0000010000000 | 1100010000000 | 0000011001000 | 128 |
| 0 | 0x24 | 00100110110000100000 | 10010010010000100000 | 00110010010011111101 | 1056 |

From the common end mask, append any achievable tail using identical additional source bits. Every individual background has the same exponential growth rate: a connector of d arbitrary source bits can send any initial mask to any other, paying at most d extra read positions. Thus both indicated intersections have the full exponential growth rate, even though the intersection between the two winning backgrounds is eventually empty. In contrast our maximizing width-10 physical suffix 0x9f0 reduces to mask 0x1f0 at P=6, and its discrepancy language separates from all three of 0, 0x30 and 0x24 by width 3.

## Exact replay

```js

function allSeparators(P){
 const d=2*P-1,n=1<<d,m=n-1,W=(1<<(2*P+1))-1,N=n*n;
 const Y=new Uint8Array(2*n);for(let f=0;f<2*n;f++){let x=f;for(let t=0;t<P;t++)x^=((x<<1)|(x<<2))&W;Y[f]=(x>>(2*P))&1;}
 const deg=new Uint8Array(N),D=new Uint16Array(N),Q=new Uint32Array(N);let size=0,ans=0;
 for(let u=0;u<n;u++){const a=Y[2*u]+Y[2*u+1];for(let v=0;v<n;v++){const b=Y[2*v]+Y[2*v+1],i=u*n+v;deg[i]=a*b+(2-a)*(2-b);if(!deg[i]){Q[size++]=i;D[i]=1;}}}
 for(let z=0;z<size;z++){
  const i=Q[z],u=i>>d,v=i&m,up=u>>1,vp=v>>1;
  for(let a=0;a<=1;a++)for(let b=0;b<=1;b++){
   if(Y[u+a*n]!==Y[v+b*n])continue;
   const j=(up+a*(n>>1))*n+(vp+b*(n>>1));
   if(D[j]<=D[i])D[j]=D[i]+1;
   if(--deg[j]===0){Q[size++]=j;ans=Math.max(ans,D[j]);}
  }
 }
 const hist=[],rows=new Uint16Array(n);let max=0,w;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const x=deg[i*n+j]>0?0:D[i*n+j];hist[x]=(hist[x]||0)+1;if(x){rows[i]++;rows[j]++;}if(max<x){max=x;w=[i,j];}
 }
 return {n,d,D,deg,hist,rows,size,max,w};
}

const summary=[];
for(let p=1;p<=6;p++){
 const r=allSeparators(p), pairs=r.n*(r.n-1)/2;
 summary.push([p,pairs-r.hist[0],r.hist[0],r.max]);
 if(p!==6)continue;
 if(r.w.join()!=="54,403"||r.hist[16]!==20)throw Error("extreme");
 const packing=[21,42,85,149,170,213,277,298,341,426,469,533,554,597,661,682,725,853,938,1237,1493,101,229,357,485,741,997,1509,1765,53,309,437,565,821,949,1205,107,138,413,650,669,205];
 for(let i=0;i<packing.length;i++)for(let j=i+1;j<packing.length;j++){
  const k=packing[i]*r.n+packing[j];
  if(r.deg[k]||r.D[k]>9)throw Error("packing");
 }
}
function read(u,word){let v="";for(const b of word){
 const f=2*u+Number(b);let x=f;for(let t=0;t<6;t++)x^=((x<<1)|(x<<2))&8191;
 v+=(x>>12)&1;u=f&2047;
 }return [v,u];}
if(read(54,"000100100001000")[0]!=="100111101011111"||
 read(403,"000001111010001")[0]!=="100111101011111")throw Error("extreme word");
for(const [b,x,y] of [[48,"0000010000000","1100010000000"],
 [36,"00100110110000100000","10010010010000100000"]]){
 if(read(0,x).join()!==read(b,y).join())throw Error("common connector");
}
console.log(summary);
```
