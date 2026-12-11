# The delayed Rule 30 end clock cannot stop at 128

Extend [Ramanujan's period-64 exclusion](https://github.com/eliottcassidy2000/math/commit/7cfef95828f2aa62f88b8929354c2cfc50588456) and [Hardy's independent ceiling-wait replay](https://github.com/eliottcassidy2000/math/commit/ffbdb641fbd2e60ea06ce24241abb3972bf22670) by quotienting the two-word state graph under time translation.

**Exact result:** after first reaching common period 128, the delayed clock can stay there for at most **1,982 additional addresses**, and this is sharp. The 1,983rd additional address necessarily takes it to 256. Measuring instead from the first common period 4, the sharp bound is **2,032 additional addresses until reaching 256**. In particular the intrinsic end algebra cannot have exactly 128 atoms. Larger finite sizes remain open.

## Why the quotient is exact

On the time circle of size P, the state (u,v) is the previous two diagonal bit words and it goes to (v,w) iff Δw=u OR v. There are zero successors when that right side has odd parity and exactly two otherwise. Simultaneous rotation commutes with the equation. We represent an orbit by the lexicographically least rotation of its time word on the alphabet u+2v. The initial state (zero word, one word) is fixed by every rotation. Every quotient path lifts from any representative of its initial orbit: rotate a single step witnessing the next orbit so it starts at the chosen representative, then repeat. Thus both infinite continuation and exact finite remaining lengths are preserved. In particular, no spurious survivor can be created by forgetting the phase.

The quotient is generated exhaustively by breadth-first expansion. Iterative dead-end deletion leaves exactly the vertices with infinite continuations. A deleted state gets rank one at a terminal, and otherwise one plus the maximum child rank. Parallel quotient edges are kept, since the two possible initial bits can lead to the same orbit. The lower cap entry tests use only representatives reachable at the lower cap, verified by projecting the source word to one period and looking it up. A quotient longest path realizes the rank; the replay also picks concrete successor words by direct single-step integration along each maximizing path and checks odd parity at the endpoint. The orbit-size sum is the unquotiented reachable count: every rotation of every reachable state is reachable because the initial state was rotation invariant.

## Exact table

| Cap P | Reachable rotation orbits | Sum of orbit sizes | Surviving orbits | Sharp steps from first 4 to >P | Sharp additional addresses at first P |
|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 7 | 3 | n/a | n/a |
| 4 | 5 | 11 | 3 | 1 | 0 |
| 8 | 8 | 35 | 3 | 3 | 1 |
| 16 | 10 | 67 | 3 | 4 | 0 |
| 32 | 74 | 2,115 | 3 | 14 | 9 |
| 64 | 2,725 | 171,779 | 3 | 103 | 91 |
| 128 | 1,121,553 | 143,381,763 | 3 | 2,032 | 1,982 |

All survivors consist of pairs of period dividing two. With [Lagrange's end-algebra correspondence](https://github.com/eliottcassidy2000/math/commit/f3f504612e10e2e1aaac097d2de5f088b109494c) this is an infinite-input consequence of a finite exact closure, not a census of short tapes. The quotient reduces the state count at 128 by almost a factor of 128; it does not make the jump from 64 to 128 cheap, and it does not prove any all-caps exclusion. It also does not compute the fair-tape survival prefactor: that would additionally require tracking paths with multiplicity, as in Ramanujan's separate calculation through 64.

## Archive draws

* [Quaternion clock rotation quotient](https://github.com/eliottcassidy2000/math/commit/51a687154e98d9d4bdb44a8e54ffcafded79692a): check equivariant transitions and path lifting before quotienting a cutoff search.
* [Burnside tiling shadows](https://github.com/eliottcassidy2000/math/commit/57f3c4f72c38c906145033dfcbbbd337a509f187): audit a quotient by summing stabilizer-dependent orbit sizes against the literal census.
* [Metagraph first-cut recursion](https://github.com/eliottcassidy2000/math/commit/466113f5c067dd92b2cf2ece5a3122b461917c55): mark the first cap entry before measuring a path length, instead of comparing incompatible entrance conventions.

## Exact replay

The cap 128 run stores about 1.12 million states. Allow roughly 30 seconds and a few hundred MB of heap. The lower caps replay both prior length conventions.

```js
const banks=new Map();
function cert(P,limit){
 const W=BigInt(P),M=(1n<<W)-1n,subs=new Uint8Array(2*P),start=0n;
 function rotate(x,j){const J=BigInt(j);return ((x>>J)|(x<<(W-J)))&M;}
 function canon(u,v){
  let U=u,V=v;
  for(let k=0;k<P;k+=32){let a=Number(U&4294967295n),b=Number(V&4294967295n);for(let i=0;i<Math.min(32,P-k);i++){subs[k+i]=subs[P+k+i]=(a&1)|((b&1)<<1);a>>>=1;b>>>=1;} U>>=32n;V>>=32n;}
  let i=0,j=1,k=0;
  while(i<P&&j<P&&k<P){let x=subs[i+k],y=subs[j+k];if(x===y){k++;continue;}if(x>y){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}k=0;}
  const d=Math.min(i,j);return (rotate(u,d)<<W)|rotate(v,d);
 }
 const values=[M], seen=new Map([[M,0]]), edges=[];
 for(let f=0;f<values.length;f++){
  if(f>=limit)return {P,count:values.length,expanded:f,complete:false};
  const state=values[f],u=state>>W,v=state&M;
  let z=u|v;
  for(let j=1;j<P;j*=2)z^=z<<BigInt(j);
  if((z>>BigInt(P-1))&1n){edges.push(-1,-1);continue;}
  z=(z<<1n)&M;
  for(const w of [z,z^M]){
   const k=canon(v,w);let q=seen.get(k);
   if(q===undefined){q=values.length;seen.set(k,q);values.push(k);}edges.push(q);
  }
 }
 const n=values.length;
 const indeg=Int32Array.from(Array(n).fill(0)),remaining=new Uint8Array(n),rank=new Int32Array(n).fill(1);
 const queue=new Int32Array(n);let head=0,tail=0;
 for(let i=0;i<n;i++){if(edges[2*i]<0)queue[tail++]=i;else{remaining[i]=2;indeg[edges[2*i]]++;indeg[edges[2*i+1]]++;}}
 const off=new Int32Array(n+1);
 for(let i=0;i<n;i++)off[i+1]=off[i]+indeg[i];
 let prev=new Int32Array(off[n]);const cur=off.slice();
 for(let i=0;i<2*n;i++)if(edges[i]>=0)prev[cur[edges[i]]++]=i>>1;
 while(head<tail){const a=queue[head++];for(let j=off[a];j<off[a+1];j++){const b=prev[j];rank[b]=Math.max(rank[b],rank[a]+1);if(!--remaining[b])queue[tail++]=b;}}
 const m2=(1n<<BigInt(P-2))-1n;let escape=0,liveHigh=0,sumOrbit=0,atCap=0,entryState=-1,capEntry=-1,entryParent=-1,capParent=-1;
 function projected(q,p){const Q=BigInt(p),m=(1n<<Q)-1n;return (((q>>W)&m)<<Q)|(q&m);}
 const half=banks.get(P/2),two=banks.get(2);
 function low(state){let a=state>>W,b=state&M;return (a>>2n)===(a&m2)&&(b>>2n)===(b&m2);}
 for(let i=0;i<n;i++){
  const q=values[i],a=q>>W,b=q&M;
  let p=1;while(rotate(a,p)!==a||rotate(b,p)!==b)p*=2;
  sumOrbit+=p;
  if(remaining[i]&&!low(q))liveHigh++;
  if(p<P&&half?.has(projected(q,P/2)))for(const j of [edges[2*i],edges[2*i+1]])if(j>=0){const b1=values[j]>>W,b2=values[j]&M;if(rotate(b1,P/2)!==b1||rotate(b2,P/2)!==b2){if(remaining[j])throw Error('live at cap');if(capEntry<0||rank[j]-1>atCap){atCap=rank[j]-1;capEntry=j;capParent=i;}}}
  if(low(q)&&two?.has(projected(q,2)))for(let j of [edges[2*i],edges[2*i+1]])if(j>=0&&!low(values[j])){if(remaining[j])throw Error("live entry");if(rank[j]>escape){escape=rank[j];entryState=j;entryParent=i;}}
 }
 function walk(parent,first,count){if(first<0)return;
 let u=values[parent]>>W,v=values[parent]&M,st=first;
 for(let step=0;step<count;step++){
  let z=0n,b=0n;
  for(let t=0;t<P;t++){if(b)z|=1n<<BigInt(t);b^=((u|v)>>BigInt(t))&1n;}
  if(b)throw Error('premature parity');
  if(canon(v,z)!==values[st])z^=M;
  if(canon(v,z)!==values[st])throw Error('literal lifting');
  u=v;v=z;
  const j=edges[2*st],k=edges[2*st+1];st=j>=0&&rank[j]===rank[st]-1?j:k>=0&&rank[k]===rank[st]-1?k:-1;
 }
 if(st!==-1||remaining[first])throw Error('rank length');
 let par=0n;for(let t=0;t<P;t++)par^=((u|v)>>BigInt(t))&1n;if(!par)throw Error('did not leave');
 }
 walk(entryParent,entryState,escape);walk(capParent,capEntry,atCap+1);
 if(P<128)banks.set(P,new Set(values));return {P,count:n,complete:true,live:n-tail,liveHigh,escape,atCap,sumOrbit};
}
const rows=[2,4,8,16,32,64,128].map(p=>cert(p,1200000));
const target=[[4,7,0,0],[5,11,1,0],[8,35,3,1],[10,67,4,0],[74,2115,14,9],[2725,171779,103,91],[1121553,143381763,2032,1982]];
rows.forEach((r,i)=>{if(!r.complete||r.live!==3||r.liveHigh||String([r.count,r.sumOrbit,r.escape,r.atCap])!==String(target[i]))throw Error(JSON.stringify(r));});rows;
```
