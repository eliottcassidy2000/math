# Palette repair retracts to the common bank, but detours have two distinct supports

[Heraclitus](heraclitus_erdos151_four_pocket_palette_repair_isometry_20261212.md) showed that the 90 common masks are isometric in the single-bit repair graphs for the larger order-15, -18, and -24 pockets. They satisfy a stronger property: **each larger graph has a distance-nonincreasing retraction to the common bank**. It fixes every common mask; one legal flip always maps to either one legal flip or a pause. This does not assert geodesic convexity, nor that the retraction preserves individual coordinates.

A separate exact support test for the order-24 detour from 851 to 931 gives **two possible minimum supports**. Number the 12 bits 0–11. The four changing endpoint bits are 4,5,6,7. If T is the set of agreeing bits permitted to move, a repair exists iff T contains either {0,1,2,3} or {8,9,10,11} in full. Whenever it exists, a shortest repair still has length 12. So not one agreeing bit is universally mandatory, but there are two alternative four-bit groups, one of which must be freed. This prices step-phase flips, not physical edge edits.

## Certificates

Build each graph by enumerating all 4096 masks and testing all triangle relations in the three start phases. Distances are ordinary breadth-first distances. For a noncommon vertex v, restrict its possible image to the common vertices w satisfying d_common(w,c)≤d_large(v,c) for every common vertex c. Any nonexpansive retraction must satisfy these tests. For edges between noncommon vertices, discard a candidate if a neighboring domain has no image at distance at most one. Split the first still-nonsingleton domain and recurse. The replay finds explicit assignments after 1, 13 and 31 nodes, fixing the common bank, and independently checks every edge: 228, 276 and 360, respectively. A map taking edges to edges or pauses is nonexpansive by applying it to a shortest path.

For the two-support claim, test all 256 subsets of the agreeing coordinates. In each induced allowed-flip graph find the distance from 851 to 931. The only inclusion-minimal successful subsets are the two displayed four-bit groups; the code also checks every other subset against their upper closure. The distinction between one mandatory bit and one mandatory group cannot be read off the unrestricted shortest distance.

## Older appearances of the exact numbers

- The November [self-converse Hamilton-count audit](../hypotheses/HYP-9520-the-eternally-black-values.md) lists **both 851 and 931** as counts born at tournament order nine and in its certified black interval. Our two numbers are binary label strings, not counts of Hamilton paths. In one study a symmetry rule removes particular integer values; in the other the endpoint labels survive but all shortest unconstrained paths are removed. That difference suggests using a distance filtration, not only a present/absent table, when comparing restricted reconfiguration problems.
- The **4,005** common endpoint pairs are C(90,2). Independently **4005** is the reduced denominator of 4693/4005 in the September [reciprocal Newton-ratio hostile](continuing8_20260906_ballot_repair.md), where a reciprocal multiset still exhibits maximal alternating change. It is also a byte count for one 128×128 case in the March [photo-compression audit](photo_codec.out). No numerical identification is proposed.

## Replays

```js
const cases=[[12,[1,2,4,5]],[15,[1,2,4,5]],[18,[1,2,4,8]],[24,[1,2,4,8]]];
function lits(n,s){const E=new Set(s.flatMap(a=>[a,n-a])),T=new Set();const ix=(a,b)=>{let d=(b-a+n)%n,i=s.indexOf(d);return i>=0?3*i+a%3:3*s.indexOf(n-d)+b%3;};for(let a=0;a<3;a++)for(let b=0;b<n;b++)for(let c=b+1;c<n;c++)if(E.has((b-a+n)%n)&&E.has((c-a+n)%n)&&E.has(c-b))T.add([ix(a,b),ix(a,c),ix(b,c)].sort((a,b)=>a-b).join(','));return T;}
const banks=cases.map(([n,s])=>lits(n,s));
const V=b=>Array.from({length:4096},(_,i)=>i).filter(m=>[...b].every(t=>{const z=t.split(',').reduce((s,x)=>s+(m>>+x&1),0);return z===1||z===2}));
const S=banks.map(V);
function dist(s,a,allow=4095){const E=new Set(s),d=new Map([[a,0]]),q=[a];for(const v of q)for(let b=1;b<4096;b<<=1)if(allow&b){const w=v^b;if(E.has(w)&&!d.has(w)){d.set(w,d.get(v)+1);q.push(w);}}return d;}
const common=S[0], D=common.map(v=>dist(common,v)); const row=[];
for(const ss of S.slice(1)){
 let dd=common.map(v=>dist(ss,v));
 const out=ss.filter(v=>!D[0].has(v));
 const domains=new Map(out.map(v=>[v,common.filter((w,i)=>common.every((a,j)=>D[j].get(w)<=dd[j].get(v)))]));
 const bad=out.find(v=>!domains.get(v).length),size={};
 for(const a of domains.values())size[a.length]=(size[a.length]??0)+1;row.push({size,bad});
}
const [u,v]=[851,931],d=u^v,agree=4095^d,bc=x=>x?1+bc(x&(x-1)):0; const stats={};
for(let s=agree;;s=(s-1)&agree){const z=dist(S[3],u,d|s).get(v),k=bc(s);if(z!==undefined){const q=stats[k]??{count:0,min:100,max:0,example:null};q.count++;q.max=Math.max(q.max,z);if(z<q.min){q.min=z;q.example=s;} stats[k]=q;}if(!s)break;}
console.log({row,stats});
const reduced=[];
for(const ss of S.slice(1)){
 const dd=common.map(a=>dist(ss,a)), out=ss.filter(v=>!D[0].has(v));
 const nb=out.map(v=>out.flatMap((w,i)=>{const k=v^w;return k&&!(k&(k-1))?[i]:[];}));
 const dom=out.map(v=>common.flatMap((w,i)=>common.every((a,j)=>D[j].get(w)<=dd[j].get(v))?[i]:[]));
 let nodes=0;
 function go(X){
  nodes++;let c=true;
  while(c){c=false;for(let i=0;i<X.length;i++){const x=X[i],y=x.filter(v=>nb[i].every(j=>X[j].some(w=>D[v].get(common[w])<=1)));if(!y.length)return;if(y.length<x.length){X[i]=y;c=true;}}}
  let i=X.findIndex(x=>x.length>1);
  if(i<0)return X.map(x=>common[x[0]]);
  for(const x of X[i]){const Y=X.slice();Y[i]=[x];const z=go(Y);if(z)return z;}
 }
 const z=go(dom);if(!z)throw Error("no retraction");const f=new Map(common.map(x=>[x,x]).concat(out.map((w,i)=>[w,z[i]])));let edges=0;
 for(const a of ss)for(const b of ss){const j=a^b;if(a<b&&!(j&(j-1))){edges++;const k=f.get(a)^f.get(b);if(k&&(k&(k-1)))throw Error("not nonexpansive");}}
 reduced.push([ss.length,nodes,edges]);
}
let mins=[],ver=0;
for(let s=agree;;s=(s-1)&agree){if(bc(s)===4&&dist(S[3],u,d|s).has(v))mins.push(s);if(!s)break;}
for(let s=agree;;s=(s-1)&agree){const x=dist(S[3],u,d|s).get(v);if(x!==(mins.some(t=>(s&t)===t)?12:undefined))throw Error("frontier");ver++;if(!s)break;}
function ix(m){return Array.from({length:12},(_,i)=>i).filter(i=>m>>i&1);}
console.log({reduced,agree:ix(agree),diff:ix(d),mins:mins.map(ix),ver});
```
