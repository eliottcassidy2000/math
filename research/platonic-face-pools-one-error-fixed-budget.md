# One wrong face-pool report on the five Platonic solids

Starting from the [Petersen projective face result](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md), use the same zero-versus-exactly-two-broken-edges promise and one wrong report, with fixed parity pools. A pool measures the parity of breaks along the boundary of a set of faces. Count a set and its complement as the same cut. For the four exact rows below allowing them as separate physical reads does not improve the lower bound.

| Solid | Dual graph | Fixed distinct pools |
|---|---|---:|
| Tetrahedron | tetrahedral | 6 |
| Cube | octahedral | 7 |
| Octahedron | cube | 7 |
| Icosahedron | dodecahedral | 9 |
| Dodecahedron | icosahedral | 9 to 10; 10 if nine would use rank at most 5 |

## Proof and certificates

Encode each face by its binary membership word v. An edge shared by faces u and v has signature u XOR v. Two breaks give the XOR of two signatures, so the Hamming distance of any two signatures must be at least 3, and this condition suffices. With m edges the Hamming sphere bound is m(b+1)≤2^b. Testing b=5,6,8 for m=6,12,30 respectively gives the lower bounds. This proof also works with duplicated physical reports.

Give each dual vertex a short integer label. The following labels have distinct nonzero edge XORs, which are encoded with a distance-three linear code. Its parity-check columns are all distinct nonzero binary words. Put check columns 1,2,4 (also 8 when b≥9) first, and put the remaining columns in the stated order. To encode x, XOR the noncheck columns selected by x and use that XOR as the check bits. The final distinct-cut check is in the replay.

```js
const E={tetra:[],cube:[],octa:[],dodeca:[],icosa:[]}
for(let i=0;i<4;i++)for(let j=0;j<i;j++)E.tetra.push([i,j])
for(let i=0;i<8;i++)for(const b of [1,2,4])if(!(i&b))E.cube.push([i,i|b])
for(let i=0;i<6;i++)for(let j=0;j<i;j++)if((i>>1)!=(j>>1))E.octa.push([i,j])
for(let i=0;i<10;i++)E.dodeca.push([i,(i+1)%10],[i,i+10],[i+10,10+(i+2)%10])
for(let i=0;i<5;i++)E.icosa.push([i,(i+1)%5],[5+i,5+(i+1)%5],
  [i,5+i],[i,5+(i+4)%5],[i,10],[5+i,11])
const D={
 tetra:[[2,7,3,5],[3,5,6],3],
 cube:[[3,10,9,15,2,13,10,1],[3,5,6,7],3],
 octa:[[2,11,0,8,14,15],[3,5,6,7],3],
 dodeca:[[31,19,5,6,4,27,12,3,6,24,4,27,16,7,9,9,17,25,2,18],[3,5,6,9,15],4],
 icosa:[[0,1,8,2,16,2,4,17,6,24,15,32],[3,5,6,7,9,10],4]
}
const pop=x=>x?1+pop(x&(x-1)):0
for(const [id,[v,cols,r]] of Object.entries(D)){
 const w=v.map(x=>x<<r|cols.reduce((s,c,j)=>s^((x>>j&1)?c:0),0))
 const edge=E[id].map(([u,v])=>w[u]^w[v])
 for(let i=0;i<edge.length;i++)for(let j=0;j<i;j++)if(pop(edge[i]^edge[j])<3)throw Error(id)
 const all=(1<<w.length)-1
 const cuts=Array.from({length:r+cols.length},(_,j)=>{
  const a=w.reduce((s,x,i)=>s|((x>>j&1)<<i),0)
  return Math.min(a,a^all)
 })
 if(cuts.includes(0)||new Set(cuts).size!==cuts.length)throw Error(id)
}
```

## Where nine is still open

The icosahedral graph does not admit distinct edge XORs from vertex labels in F2^5. This eliminates every rank-five-or-lower nine-pool system (rank means the span of the edge signatures). Indeed, translating one face label to zero puts all other labels into the span of the edge signatures, because the dual is connected. Use basis normalization: the first vertex is zero and, after r independent labels have appeared, the next label is either in their span or can be normalized to the next standard basis vector. Thus the exact search does not assume injective vertex labels, only injective edge labels.

```js
const A=Array.from({length:12},(_,v)=>E.icosa.flatMap(([a,b])=>v===a?[b]:v===b?[a]:[]))
const x=Array(12).fill(-1)
let nodes=0
function go(m,r,used){
 if(m===4095)return true
 nodes++
 let v=-1,best=-1
 for(let i=0;i<12;i++)if(!(m>>i&1)){
  const d=A[i].reduce((s,j)=>s+(m>>j&1),0)
  if(d>best){v=i;best=d}
 }
 for(let z=0;z<=Math.min(31,1<<r);z++){
  if(!m&&z)break
  let seen=used,ok=true
  for(const u of A[v])if(x[u]>=0){
   const w=z^x[u]
   if(seen>>>w&1){ok=false;break}
   seen|=1<<w
  }
  if(!ok)continue
  x[v]=z
  if(go(m|1<<v,r+(z===(1<<r)),seen))return true
  x[v]=-1
 }
 return false
}
if(go(0,0,1)||nodes!==2380)throw Error("rank-five replay")
```

Although the exhaustive rank test excludes a shortened-Hamming construction in dimension 5, it does not exclude an unrestricted nine-pool bank of higher rank. In the spherical pentagon model the dual instead has five parallel edges; all signatures coincide and no number of face pools suffices. This is a difference in the dual edge geometry, not a statement about literal independent edge reports or the existence of a Moore graph.
