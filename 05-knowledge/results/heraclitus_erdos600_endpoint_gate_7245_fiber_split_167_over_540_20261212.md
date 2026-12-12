# Splitting suffix fibers raises the endpoint-gated gain to 167/540

2026-12-12. **PROVED + FINITE-EXACT.** Extends [Euler's endpoint gate with 7,110 second-axis placements](https://github.com/eliottcassidy2000/math/commit/e3857ec8eccd142d69ce9a94904c9adf24025fcd). Keep the 240 first-axis insertions and all prescribed third-and-later insertions. Refit only the independent ledgers on the first-axis old triangles. The new gate has **7,245** second-axis placements, 135 more. The limiting insertion gain is
```
751/2430 + 135/810² = 167/540 ≈ 30.9259%.
```
This is a verified construction and an exact subproblem in the 81-point tensor host, not an optimum in the two-gate subproblem, a general bound, or an Erdős #600 extremal result.

## A single quiet first-axis gate splits into nine exact problems

For a fixed first-axis old triangle, call the unused old page capacities `c_0,c_1,c_2`. Only a side of capacity 5 can gate a second-axis insertion in this construction. If precisely one side is eligible, the other two sides see the same local maximum up to orientation exchange, so they impose the smaller of their two capacities, say c. On a given oriented suffix test edge, the charged endpoint is fixed by the endpoint bijection in Euler's ledger. Therefore only insertions touching that particular suffix vertex can contribute. The uniform suffix chord set has 20 eligible chords in each of nine residue-mod-9 fibers, and every chord touching a given vertex stays in its fiber. Consequently *no constraint crosses suffix fibers*. In one fiber, for every ordered old pair x,w with x in the fiber, form the bitmask of potential chords incident to x whose other endpoint is adjacent to w. Each such mask may intersect the selected chord set in at most c entries. The exact maxima at c=0,1,2,3 are **0,6,16,20 in each fiber**, verified by the short branching rule below; greater c also admits all 20. For c=2 this gives 144 placements per single eligible side instead of the old greedy 126. The two deficient-capacity patterns (2,2,5) and (2,3,5) occur six times, contributing +108.

On each of the three (4,5,5) first-axis triangles, one quiet side can take all 180 chords and the other the 126 selected by the hexadecimal mask in the replay. Both endpoint matchings pass the joint capacity check. This gives 306 instead of 297, so adds +27. Other triangles keep their prior greedy construction. The first/second and second/later mixed-triangle exclusions are unchanged: all second-axis gates are quiet in the first factor, and the later factors still pass the unchanged fully clean suffix gate. When a third-or-later insertion could charge a tested old product edge, the second-axis contact is in a wholly clean suffix triangle; no second-axis placement can charge that contact. The remaining old-page capacities are exactly those verified here.

## Exact independent fiber search

Initialize A from [the 240-seed coordinate replay](https://github.com/eliottcassidy2000/math/commit/051daba6864bb5d34f9b474e3ae475ec27699f24), where A contains only old edges. For each fiber q, list its 20 eligible chords lexicographically. Branch as follows: from a remaining mask M with a constraint selecting more than c edges, choose any c+1 of its selected edges. At least one must be dropped; recurse on each drop. Prune a repeated mask or a mask whose size (even after only the mandatory removals for one failed constraint) cannot beat the incumbent. No assumption on the form of an optimum is used. The following is the exact replay, using the same labels also in the next block:
```js
const vv=Array.from({length:81},(_,i)=>i);
const pcs=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
const out=[];
for(let q=0;q<9;q++){
 const X=vv.filter(i=>i%9===q),B2=[];
 for(const x of X)for(const y of X)if(x<y&&((15>>(x/9|0)&1)!==(15>>(y/9|0)&1)))B2.push([x,y]);
 const U=new Set;for(const x of X)for(const y of vv)if(A[x][y]){
  let m=0;for(let i=0;i<B2.length;i++){const c=B2[i];if(c.includes(x)&&A[y][c[0]===x?c[1]:c[0]])m|=1<<i;}
  U.add(m);
 }
 const R=[];
 for(let cap=0;cap<=3;cap++){
  let best=0,bt=0,nodes=0;const ss=new Set(), rules=[...U].filter(z=>pcs(z)>cap).sort((a,b)=>pcs(b)-pcs(a));
  function go(mask,size){if(size<=best||ss.has(mask))return;ss.add(mask);nodes++;
   let w=0;for(const r of rules){const m=r&mask;if(pcs(m)>cap){w=m;break;}}
   if(!w){best=size;bt=mask;return;}
   if(size-(pcs(w)-cap)<=best)return;
   for(let i=0,j=w;i<=cap;i++){const b=j&-j;j^=b;go(mask^b,size-1);}
  }
  go((1<<20)-1,20);R.push({cap,best,bt,nodes,check:rules.every(x=>pcs(x&bt)<=cap)});
 }
 out.push({R,B2});
}
if (out.some(o=>o.R.map(x=>x.best).join()!=="0,6,16,20" || o.R.some(x=>!x.check))) throw Error("fiber result");
```

## Full new second-axis certificate

Initialize A and B from the same linked 240-seed replay, with label 2 for an insertion in B. Run this ledger on all first-axis triangles. The three mixed cases share exactly the same mask by interpreting the quiet legs in their displayed order; the ledger verifies rather than assumes that transport.
```js
const Vtx=Array.from({length:81},(_,i)=>i), con=(a,b)=>81*Math.min(a,b)+Math.max(a,b);
const Q=new Set([83,331,88,85,740,1069,826,823,1478,1807,1564,1561,2216,2545,2302,2299,3040,4021,3778,3775,4430,4759,4516,4513,5254,6235,5992,5989]);
const z=[],th=Array(9).fill(0);
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(a%9===b%9&&((15>>(a/9|0)&1)!==(15>>(b/9|0)&1))){
 const f=a%9;
 z.push({f,k:th[f]++, legs:Vtx.filter(w=>A[a][w]&&A[b][w]).flatMap(w=>[[a,w],[b,w]])});
}
const count=(u,v)=>Vtx.reduce((s,w)=>s+ +(B[u][w]===2&&A[v][w])+ +(B[v][w]===2&&A[u][w]),0);
const mixed=0xe739ce739ce5ef7bdef7bde739ce739ce6f7bdef7bdefn;
let total=0,stat={};
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(A[i][j])for(let k=j+1;k<81;k++)if(A[i][k]&&A[j][k]){
 const E=[[j,k],[i,k],[i,j]],cap=E.map(e=>5-count(...e));
 const test=Array.from({length:3},()=>new Uint8Array(2*81*81));
 const gate=[0,1,2].filter(t=>cap[t]===5);
 const shape=cap.slice().sort((x,y)=>x-y).join();
 const seen=Array.from({length:3},()=>new Set());
 function add(t,id,doCheck){
   if(cap[t]!==5||seen[t].has(id))throw Error("bad gate");
   const changes=[];
   for(let f=0;f<3;f++)if(t!==f){
     const a=E[t].includes(E[f][0])?0:1;
     for(const [e,w] of z[id].legs)changes.push([f,2*con(e,w)+(a^+(e>w))]);
   }
   if(changes.some(([f,q])=>test[f][q]>=cap[f])){if(doCheck)throw Error("page cap");return;}
   for(const [f,q] of changes)test[f][q]++;
   seen[t].add(id);
 }
 if(gate.length===1){
   const i=gate[0],q=Math.min(...cap.filter((_,j)=>j!==i)),mask=[0,0x24924,0xdf7de,0xfffff][Math.min(q,3)];
   z.forEach((v,id)=>{if(mask>>v.k&1)add(i,id,true);});
 }else if(shape==="4,5,5"){
   z.forEach((_,id)=>{if(mixed>>BigInt(id)&1n)add(gate[0],id,true);add(gate[1],id,true);});
 }else if(gate.length){
   const order=[...gate.filter(t=>Q.has(con(...E[t]))),...gate.filter(t=>!Q.has(con(...E[t])))];
   for(const i of order)z.forEach((_,id)=>add(i,id,false));
 }
 const local=seen[0].size+seen[1].size+seen[2].size;
 total+=local; stat[shape]=(stat[shape]??0)+local;
}
if(total!==7245)throw Error("incorrect total: "+total);
console.log(total,stat);
```
