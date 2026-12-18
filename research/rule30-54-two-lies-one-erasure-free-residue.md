# A 54-read bank for two lies plus one erasure

The [periodic mixed-fault profile](rule30-mod16-exact-mixed-error-erasure-table.md) gives 56 reads for distance six, which corrects two wrong replies and one flagged erasure. A nonperiodic puncture shortens this to **54** reads: keep j mod 16 outside {12,15} in the 64-grid of offsets 1024j, then also omit indices **1 and 33**. A second witness omits classes {11,15} and indices {3,35}. Both banks have exact distance six.

The 54-read bound is optimal among punctures of **any of the distance-six 56-read parents formed by whole mod-16 residue classes**, not among arbitrary fixed banks or even arbitrary punctures of the 64-grid. The structure is as follows. Of eight cyclic types for omitting two classes, four leave distance at least six. They are exactly those in the table below, written with the larger retained representative lists to fix the rotation used by the witness.
```
omitted classes  {12,15}   {11,15}   {10,15}   {7,15}
free residue         1         3       none     none
```
A residue is free if it appears in no distance-six difference mask after puncturing the parent. Every index in a non-free residue occurs in a distance-six mask, by the 16-step rotations. Only the first two parents can lose any further read. In their four-coordinate free orbits, two opposite omissions preserve distance six, two adjacent omissions lose one, and any three contain an adjacent pair. That gives the exact 54 size within these parent neighborhoods. The use of one marked free *residue* followed by a constraint on positions inside it is crucial.

## Exact replay

~~~js
const N=131072,h=1024,W=new Uint8Array(N),L=new Uint32Array(N),R=new Uint32Array(N);let x=1n;
for(let t=0;t<N;t++){W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let t=0;t<N/2;t++)if(W[t]===W[t+N/2])throw Error("half period");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+h*j)&(N-1)])(j<32?L:R)[a]|=1<<(j&31);
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const cases=[[12,15,1],[11,15,3],[10,15,-1],[7,15,-1]], arep=new Array(9).fill(true);
const test=cases.map(([a,b,v])=>({a,b,v,tight:new Set(),base:64,min:[64,64,64,64]}));
for(const q of test){
 q.keep=Array.from({length:64},(_,j)=>j).filter(j=>(j&15)!==q.a&&(j&15)!==q.b);
 q.mask=Array.from({length:16},(_,s)=>q.keep.reduce((v,j)=>v|(0x00010001<<((j+s)&15)),0));
 q.more=q.v<0?[]:[[0],[0,1],[0,2],[0,1,2]].map(Q=>{
  const drops=new Set(Q.map(j=>q.v+16*j));
  return Array.from({length:64},(_,s)=>q.keep.filter(j=>!drops.has(j)).reduce(([l,r],j)=>{
   const b=(j+s)&63;return b<32?[l|1<<b,r]:[l,r|1<<(b-32)];
  },[0,0]));
 });
}
let close=0;
for(let a=0;a<h;a++)for(let b=a+1;b<N;b++){
 const l=L[a]^L[b],r=R[a]^R[b];let d=pc(l);if(d>17)continue;d+=pc(r);if(d>17)continue;close++;
 if(d<14){
  const z=Array.from({length:16},(_,j)=>{const m=0x00010001<<j;return pc(l&m)+pc(r&m);});
  for(let g=1;g<=8;g++)if(arep[g]&&z.some((s,j)=>d-s-z[(j+g)&15]<6))arep[g]=false;
  for(const q of test)for(let s=0;s<16;s++){
   const m=q.mask[s],e=pc(l&m)+pc(r&m);
   q.base=Math.min(q.base,e);
   if(e===6)for(let j=0;j<16;j++)if(j!==q.a&&j!==q.b&&z[(j+s)&15])q.tight.add(j);
  }
 }
 for(const q of test)for(let t=0;t<q.more.length;t++)for(const [u,v] of q.more[t])
  q.min[t]=Math.min(q.min[t],pc(l&u)+pc(r&v));
}
const gaps=arep.flatMap((x,g)=>x&&g?[g]:[]);
if(gaps.join(",")!=="3,4,5,8"||close!==16551)throw Error("rooted gaps");
for(const q of test){
 const free=Array.from({length:16},(_,j)=>j).filter(j=>j!==q.a&&j!==q.b&&!q.tight.has(j));
 if(q.base!==6||free.join(",")!==(q.v<0?"":String(q.v)))throw Error("free");
 if(q.v>=0&&q.min.join(",")!=="6,5,6,5")throw Error("further punctures");
}
~~~
The rotation gap classes above are 3,4,5,8; distances 14 and higher cannot affect the base-distance-six decision after eight omissions. Distances 18 and higher cannot affect the displayed further-puncture minima after at most eleven omissions. All genuine comparisons are at the finite folded pivot, not the moving center.
