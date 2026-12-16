# The cyclic six-step repair rail first saves a tile at 109

> The [all-length certificate](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/gilbreath-3617-six-step-rail-complete-threshold-152.md) closes the rest: cost 2k+1 through 108, 2k through 151, and 2k−1 thereafter through 225.

Extend the [six-step deletion rail](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md) past the ordinary integer window by taking Rₖ={6,12,…,6k} **mod 452**, 1≤k≤225. These sites are distinct and avoid the restored coordinate 0. All other reference tiles stay fixed, and deleted tiles cannot be reinserted.

| Deletions k | Required foreign tiles |
|---|---|
| 1–108 | Exactly 2k+1 |
| 109–133 | Exactly 2k |
| 171 | Exactly 341 = 2k−1 |
| 134–225, excluding 171 | Between 2k−1 and 2k |

The first saving is not the earlier contact at distance 198. It comes from a **different** shift: the type-1 tile based at x+9 hits lane 5 at x+196. Since 6·108≡196 mod 452, the formerly uncovered final lane-5 site is supplied from 108 rungs earlier as soon as k=109. The same reuse works at every later k through 225. The lane-7 opening at site 6 is still supplied by the actual prefix. At k=171, [the independent trimming check](https://github.com/eliottcassidy2000/math/blob/2168ce846960b7c95ac229adfd6e3b04e0aed8cd/research/gilbreath-3617-six-step-rail-wrap-savings.md) permits dropping type 1 at address 131 as well. Combined with the two-lane floor below, its 341-tile construction is unrestrictedly optimal. Before 109, add one last type-6 tile as in the earlier construction.

## Lower certificate

Before 76 charge all targets in lanes (0,3), as in the earlier proof. For 76–108 switch to (0,6). At or after 109 switch to (0,7), where the prefix already covers lane 7 at x=6, so the charge becomes 2k−1. Lanes 0 and 7 are independently chargeable throughout the even rail: every foreign shift in lane 0 is even and every foreign shift in lane 7 is odd. Thus a tile cannot hit even coordinates in both lanes. Each pair is checked in the replay for a duplicate tile hitting two charged sites. In particular the charge proves a uniform floor 2k−1 after 133 without any search.

To exclude equality with the charge, each charged cell becomes one slot with seven options, and all other uncovered cells are clauses on those options. Propagate single-option clauses; when propagation stalls, every option in one unsatisfied clause is tried. The maximum is 455 calls through 133. The upper bank is checked against every required lane/cell, including the wrapped portion. This is a synthetic finite wheel repair statement, not a prime bound or a reopening of equal-ratio uniqueness.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
function exact(k,A,limit=200){
const R=Array.from({length:k},(_,i)=>mod(6*(i+1))),rset=new Set(R), a=[],D=[];
for(let x of R)for(let j of A)if(!F[j].includes(x))D.push(Array.from({length:7},(_,i)=>i*452+mod(x-S[i][j])));
for(let x of R)for(let j of [0,1,2,3,4,5,6,7].filter(j=>!A.includes(j)))if(!F[j].includes(x))a.push([j,x]);
let dup=false;const dict = new Map;D.forEach((xs,g)=>xs.forEach((t,i)=>{if(dict.has(t))dup=true;dict.set(t,[g,1<<i]);}));
if(dup)return {answer:'double'};const clauses = a.map(([j,x])=>S.flatMap((q,i)=>{const v=dict.get(i*452+mod(x-q[j]));return v?[v]:[];}));
let nodes=0;
function rec(ds){
 if(++nodes>limit)return 'cap';
 let redo=true;
 while(redo){
  redo=false;let best=null;
  for(const clause of clauses){
   if(clause.some(([g,m])=>ds[g]===m))continue;
   const opts=clause.filter(([g,m])=>ds[g]&m);
   if(!opts.length)return null;
   if(opts.length===1){const [g,m]=opts[0];ds[g]=m;redo=true;continue;}
   if(!best||opts.length<best.length)best=opts;
  }
  if(redo)continue;
  if(!best)return ds.map((m,g)=>D[g][31-Math.clz32(m&-m)]);
  for(const [g,m] of best){if(!(ds[g]&m))continue;const nd=ds.slice();nd[g]=m;const out=rec(nd);if(out)return out;ds[g]&=~m;}
  return null;
 }
}
const answer=rec(Array(D.length).fill(127));return {k,nodes,answer};
}

function verify(k){
 const R=Array.from({length:k},(_,i)=>mod(6*(i+1)));
 const base=R.flatMap(x=>[[5,x],[1,mod(x+9)]]);
 const fully=C=>{
   const cover=new Set(C.flatMap(([i,z])=>S[i].map((d,j)=>j*N+mod(z+d))));
   return R.every(x=>F.every((f,j)=>f.includes(x)||cover.has(j*N+x)));
 };
 const C=k<109?base.concat([[6,mod(R[k-1]-198)]]):k===171?base.filter(([i,z])=>i!==1||z!==131):base;
 if((k===171&&C.length!==341)||new Set(C.map(([i,z])=>i*N+z)).size!==C.length||!fully(C))throw Error('upper '+k);
 if(k<109 && fully(base))throw Error('unexpected base repair '+k);
 if(k<=133){
   const A=k<=75?[0,3]:k<109?[0,6]:[0,7];
   const r=exact(k,A,500);
   if(r.answer!==null)throw Error('lower '+k);
   return r.nodes;
 }
 return 0;
}
let max=0;
for(let k=1;k<=225;k++)max=Math.max(max,verify(k));
if(max!==455)throw Error('audit');

```
