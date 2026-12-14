# Deepest one-hot triangles: disjointness and exact shared-pulse cancellation

Use normalized half-gaps, a raw cap H, and at most one gap at least 4 per cell's input window. The exact one-hot cutoffs and sufficient wheels are in the accompanying [one-hot proof](./fermat_gilbreath_one_hot_wheel_exact_caps_7_to_10_20261214.md). We classified **all** proper suffix–prefix joins among the fully admissible bad words at the last possible depth. An overlap is overlap of gap slots, not merely touching at one prime endpoint.

| Cap | Last bad depth | Extremal literal words | Matching joins | Admissible joins |
|---:|---:|---:|---:|---:|
|7|25|4|12|0|
|8|25|14|62|0|
|9|29|4|34|2|
|10|36|4|24|0|

A single mod-11 test vetoes every cap-7 join. Mod 7 and mod 11 jointly veto all cap-8 joins. Mod 7 alone vetoes all cap-10 joins (mod 13, 19 or 23 each do so as well). These are assertions about these specified finite extremal words, not about other shallower or taller cells. A join can have two separate hot gaps, so the nonoverlap tests do not need a global one-hot quota.

At cap 9 the two admissible joins are reversals:
```
2223212202221231012321922122322
2232212291232101321222022123222
```
Each has one hot digit total, shared by its two 30-gap windows. The two consecutive depth-29 cells both equal 2, so their common depth-30 cell is exactly 0. Thus a blanket nonoverlap claim is false in the admissible-word model, but its only failure in this extremal family is an exact cancellation on the next fold. The actual prime realization of either joined word is not asserted.

The replay enumerates all extremizers via the bad-parent recurrence, then checks every ordered suffix–prefix overlap directly and recomputes all wheel exhaustions on the joined offsets. With at most 73 gaps, primes beyond these residue slots cannot veto. Big-prime verification is done on literal offsets, not with the low-bit search masks.
```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w===W){onHit(txt);return;}
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}
const singleton=[[3,"000301103213114400030330303313022203033"],[5,"202122013132131202212223131013104021802"],[7,"012021012322212021201322212021024322812"],[23,"010132122322212021087012310123222123101"]];
const edges=[[[11,13],"321021232101321312322120210750123212232"],[[13,17],"313210123213123210132122232101202108402"],[[11,17],"212322132120123210132107801321012321021"],[[11,19],"321232120123210132197013212223221232101"]];
function check(w,P,H,K,D){
 const a=actual(w);if(w.length!==D+1||[...w].some(x=>parseInt(x,16)>H)||[...w].filter(x=>parseInt(x,16)>=4).length>K||a[0]<2||String(a[1])!==String(P))throw Error(JSON.stringify([w,a,P]));
}
for(const [p,w] of singleton)check(w,[p],8,2,38);
for(const [e,w] of edges)check(w,e,e.includes(19)?9:8,2,38);
const out=[];
for(const [H,total] of [[8,5092],[9,5810]]){
 const P=[3,5,7,23], req=edges.slice(0,H===8?3:4).map(e=>e[0]), g={};
 const a=scan(H,2,38,P,w=>{
  const [ap,ex]=actual(w);if(ap<2||!req.some(E=>E.every(x=>ex.includes(x))))throw Error(w);
  g[ex]=(g[ex]||0)+1;
 });
 if(a.hist[38]!==total)throw Error('shape count');
 out.push({H,K:2,total,visits:a.visits,g});
}
const singles=[
[7,26,[3,5,7,11,13,17],["340001000333103332202102031","401022120212021222322212223","122040123210123212220210101","202131231313213123221202107","213123101013212232210132107","321312321232122232101202107"]],
[8,26,[3,5,7,11,13,17],["340001000333103332202102031","401022120212021222322212223","122040123210123212220210101","202131231313213123221202107","321312321013212232221202108","321312321232122232101202107"]],
[9,30,[3,5,7,11,13],["1200230003222322340001000122030","2021222324012021022122232221220","3210212021222313120221922132210","2122231021231201321201322191010","1223213123101013212232210132108"]]
];
for(const [H,D,P,W] of singles){P.forEach((p,i)=>check(W[i],[p],H,1,D));const a=scan(H,1,D,P);if(a.hist[D])throw Error("not sufficient");out.push({H,K:1,D,P,visits:a.visits});}
console.log(JSON.stringify(out));
const Q=[3,5,7,11,13,19],a10=["01200212003222322340001000122030032220","1321220210222a013123222212220101310120","1222312220222120212220222a222322120213","101232122232123222a2220212220213123210","312312223221232101321312322123210a0123","22021312310213212223210123210a02120210"];
Q.forEach((p,i)=>check(a10[i],[p],10,1,37));
check("1223131232213212223210123210a02120212",[],10,1,36);
const r10=scan(10,1,37,Q);if(r10.hist[37]||r10.visits!==164201)throw Error('cap ten');
console.log(JSON.stringify({H:10,D:37,Q,visits:r10.visits}));

const opt=[[7,26,4,12,0,[11]],[8,26,14,62,0,[7,11]],[9,30,4,34,2,[]],[10,37,4,24,0,[7]]];
const pp=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
for(const [H,D,N,J,A,veto] of opt){
 const ws=[];scan(H,1,D-1,pp.filter(p=>p<=29),w=>{if(actual(w)[1].length===0)ws.push(w);});
 if(ws.length!==N)throw Error('extremizer size');
 let joins=0,ad=0;
 for(const w of ws)for(const v of ws)for(let s=1;s<w.length;s++)if(w.slice(s)===v.slice(0,w.length-s)){
  joins++;const z=w+v.slice(w.length-s),o=[0];for(const g of z)o.push(o.at(-1)+parseInt(g,16)+1);
  const rejects=pp.filter(p=>new Set(o.map(t=>t%p)).size===p);
  if(!rejects.length){ad++;if(s!==1||[...z].filter(g=>parseInt(g,16)>=4).length!==1||actual(z)[0]!==0)throw Error('admissible splice');}
  if(veto.length&&!veto.some(p=>rejects.includes(p)))throw Error('disjointness wheel');
 }
 if(joins!==J||ad!==A)throw Error('join census');
 console.log(JSON.stringify({H,D,N,joins,ad}));
}

```
