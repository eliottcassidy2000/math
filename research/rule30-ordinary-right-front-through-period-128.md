# Ordinary Rule 30: one infinite right-front orbit through temporal divisor 128

**Finite-exact result about infinite spatial extension; no claim at divisor 256 or about the center column.** This extends the [ordinary Rule 30 history-graph census through divisor 64](https://github.com/eliottcassidy2000/math/commit/34eeb66549cfdb8d5f9c30a7d55d0138f66bd7c1). It does not use or apply to the complementary reset rule. The atlas's older [Rule 30 rows and nested-chart distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) and the [rooted observation seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) motivate rooting first, then quotienting only the common observation phase.

At speed one to the right and given a leading 1 with zeros to its right, write the moving front as x'_j=x_j XOR (x_(j−1) OR x_(j−2)). At temporal divisor t, the history-pair transition is (a,b)→(b,v) for Dv=a OR b, with D the cyclic time difference. Even weight of a OR b is necessary and sufficient; there are then exactly two complementary solutions. Start at (0,1^t).

**Time rotations do not change spatial survivability.** The cyclic time shift group acts simultaneously on both histories and commutes with D and OR. The rooted pair is fixed. In the quotient, retain one vertex per common rotation class, and keep edge multiplicity: complementary successors can land in the same class. Every rooted walk in the ordinary graph projects. Conversely any edge from a class can be lifted starting from *any* representative of that class, by shifting any witness for the edge in time. Hence an infinite path in the quotient lifts one step at a time, and iterated sink removal is exact in the quotient. This is not an unmarked spatial relabeling or a claim that quotient paths determine a unique labelled orbit. The two phases at the live root choice are merged but the two edges are retained.

The rooted reachable graph, before peeling sinks:
```
temporal divisor   rotation classes    labelled history pairs
             4                  5                        11
            16                 10                        67
            32                 74                     2,115
            64              2,725                   171,779
           128          1,121,553               143,381,763
```
The labelled total is a sum of orbit sizes, computed as the least simultaneous temporal shift of the representative. At 128 the complete quotient has just three live states: the root (0,1^t), the class (1^t,A), and the class (A,B), with A=1010… and B its complement. The two root edges go to the middle class; the middle has exactly one live edge to the last class; the last has exactly one live edge, to itself. The lifts are the same two phase choices of a single alternating-tail period-two orbit. In particular **no anchored infinite right-moving front of exact periods 4 through 128 (powers of two) exists**. Every finite prefix is triangular, so its period is a power of two. That observation does not prove every infinite front has finite period.

The implementation canonically rotates the word of four-symbol paired history values using the two-candidate minimum rotation scan. Reachable orbit closure and incoming-edge sink peeling are exact; no random sampling and no width cap enter the reported figure. The numerical cap is only a resource stop and was not reached. The code reproduces the older raw counts independently by summing phase orbit sizes. It does not recensus the finite-width exact-128 orbit counts.

```js
function model(t,cap=250000){
const k=BigInt(t),mask=(1n<<k)-1n,shifts=[];for(let j=1;j<t;j*=2)shifts.push(BigInt(j));
const arr=new Uint8Array(2*t), bits=Array.from({length:t},(_,i)=>BigInt(i));
const r=(a,n)=>(a>>BigInt(n))|((a<<BigInt(t-n))&mask);
function canon(a,b){
 for(let c=0;c<t;c+=32){let u=Number((a>>bits[c])&0xffffffffn),v=Number((b>>bits[c])&0xffffffffn);for(let i=0;i<32&&c+i<t;i++){arr[c+i]=arr[c+i+t]=2*(u&1)+(v&1);u>>>=1;v>>>=1;}}
 let i=0,j=1,k=0;
 while(i<t&&j<t&&k<t){const d=arr[i+k]-arr[j+k];if(!d){k++;continue;}if(d>0){i+=k+1;if(i<=j)i=j+1;}else{j+=k+1;if(j<=i)j=i+1;}k=0;}
 const z=Math.min(i,j);
 return (r(a,z)<<BigInt(t))|r(b,z);
}
const root=mask,keys=[root],ids=new Map([[root,0]]), edges=[];
for(let i=0;i<keys.length;i++){
 if(keys.length>=cap)return {t,done:i,size:keys.length,capped:true};
 const a=keys[i]>>k,b=keys[i]&mask; let v=a|b;for(const h of shifts)v^=(v<<h)&mask;
 if(v>>(k-1n)){edges.push(-1,-1);continue;}
 for(const w of [v,v^mask]){const x=canon(b,w);let j=ids.get(x);if(j===undefined){j=keys.length;ids.set(x,j);keys.push(x);}edges.push(j);}
}
let size=keys.length, cnt=new Uint8Array(size), indeg=new Uint32Array(size);
for(let i=0;i<edges.length;i++)if(edges[i]>=0){cnt[i>>1]++;indeg[edges[i]]++;}
const pref=new Uint32Array(size+1);for(let i=0;i<size;i++)pref[i+1]=pref[i]+indeg[i];
const cur=pref.slice(),rev=new Uint32Array(pref[size]);for(let i=0;i<edges.length;i++)if(edges[i]>=0)rev[cur[edges[i]]++]=i>>1;
const Q=[];for(let i=0;i<size;i++)if(!cnt[i])Q.push(i);
for(let i=0;i<Q.length;i++){const j=Q[i];for(let x=pref[j];x<pref[j+1];x++){let v=rev[x];if(--cnt[v]===0)Q.push(v);}}
let live=keys.filter((_,i)=>cnt[i]);
let total=0;const si=BigInt(t);for(const x of keys){const a=x>>si,b=x&mask;let d=1;while(d<t&&(r(a,d)!==a||r(b,d)!==b))d*=2;total+=d;}
return {t,size,total,live:live.map(x=>x.toString(16)),liveEdges:live.map(x=>[edges[2*ids.get(x)],edges[2*ids.get(x)+1]].filter(j=>j>=0&&cnt[j]>0).map(j=>keys[j].toString(16)))};
}
for(const [t,n,m] of [[4,5,11],[16,10,67],[32,74,2115],[64,2725,171779],[128,1121553,143381763]]){
 const r=model(t,1350000);
 const root="f".repeat(t/4), mid=root+"a".repeat(t/4), last="a".repeat(t/4)+"5".repeat(t/4);
 if(r.size!==n||r.total!==m||JSON.stringify(r.live)!==JSON.stringify([root,mid,last])
  ||JSON.stringify(r.liveEdges)!==JSON.stringify([[mid,mid],[last],[last]]))throw Error(JSON.stringify(r));
 console.log(t,n,m);
}
```
