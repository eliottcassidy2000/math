# Adaptive first-hit audit on the 69 marked Gilbreath survivors

Use the [combined cap-1000 and cap-3000 masks](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md). The candidates are the marked start/core rows, with one hypothetical all-zero row to be accepted. An address is a compositeness check only when it is wanted in that core. A physical check is never reread.

- One erasure: **five feedback reads suffice through offset 212**, versus six fixed reads whose earliest endpoint is 216. Five is globally necessary, since an erasure may consume the first query and four clean checks are necessary on the all-zero transcript. No five-read adaptive tree exists below offset 212.
- One wrong Boolean report: **eight feedback reads suffice through offset 212**, where nine fixed reads are necessary. Eight is sharp at this endpoint, and no endpoint below 212 suffices at any depth because one row has fewer than three genuine hits there. At least through offset 510, increasing the horizon does not buy a seventh-read strategy; no unbounded-horizon adaptive lower bound is claimed.

The key is that only paths still compatible with the all-zero row need be searched. With one lie, a second positive read rejects. On the all-zero spine keep the candidate sets with zero and one disagreement. At the first positive report, the ideal row's lie is spent. The continuation along zero reports is just a fixed cover with demands two and one, according to the prior disagreement count. For an erasure, the branch at that report needs an ordinary cover. This explicitly uses the time of the first report, not Gilbreath's first fold.

A tree entry is `[address, side continuation]`; a zero answer continues down the displayed spine, and a first positive answer (lie model) or erasure (erasure model) follows its side list. Accept after exhausting a list or spine, reject after the second positive in the lie model or the first in the erasure model. The two trees are:
```js
const E=[[0,[6,2,212,14]],[2,[6,212,156]],[6,[14,74]],[66,[74]]];
const L=[[0,[6,164,2,14,30,180,66]],[2,[6,66,14,152,180,156]],[6,[164,14,74,212,30]],[14,[74,212,164,30]],[66,[74,212]],[180,[30,152]],[74,[212]]];
```

Replay, using `A` from the previous combined census. The search branches on all candidate addresses on its spine, and a side cover branches on an unmet row with the fewest extra options. Both are exhaustive. The failed-state key is the set of remaining addresses: on an all-zero path this determines its prior disagreement sets and remaining budget.

```js
function adaptive(A,cap,B,kind){
 const V=[...new Set(A.flat())].filter(x=>x<=cap).sort((a,b)=>a-b);
 const rows=A.map(r=>new Set(r)),mask=V.map(d=>rows.reduce((m,r,i)=>r.has(d)?m|(1n<<BigInt(i)):m,0n));
 const full=(1n<<BigInt(A.length))-1n;
 function covers(one,two,available,b){
  if(!(one|two))return [];
  if(!b)return null;
  let pick=null,best=Infinity;
  for(let i=0;i<A.length;i++){const t=1n<<BigInt(i);if(!((one|two)&t))continue;
   const cand=available.filter(j=>mask[j]&t),need=two&t?2:1;
   if(cand.length<need||b<need)return null;
   if(cand.length-need<best){pick=cand;best=cand.length-need;}
  }
  for(const j of pick){
   const q=covers(one&~mask[j]|two&mask[j],two&~mask[j],available.filter(x=>x!==j),b-1);
   if(q)return [V[j],...q];
  }
  return null;
 }
 const dead=new Set();
 function go(z,o,available,b){
  if(!(z|o))return [];
  if(!b)return null;
  const key=available.join(",");if(dead.has(key))return null;
  const pre=covers(kind==="lie"?o:z,kind==="lie"?z:0n,available,b);
  if(!pre){dead.add(key);return null;}
  const order=available.slice().sort((a,b)=>Number(pre.includes(V[b]))-Number(pre.includes(V[a])));
  for(const j of order){
   const v=mask[j],w=available.filter(x=>x!==j);
   const side=kind==="lie"?covers(z&~v|o&v,z&v,w,b-1):covers(z,0n,w,b-1);
   if(!side)continue;
   const q=kind==="lie"?go(z&~v,o&~v|z&v,w,b-1):go(z&~v,0n,w,b-1);
   if(q)return [[V[j],side],...q];
  }
  dead.add(key);return null;
 }
 return go(full,0n,V.map((_,j)=>j),B);
}
function check(row,tree,kind,ideal){
 const set=new Set(row);
 function walk(plan,k,h,spent,seen,count){
  if(!plan.length){if(!ideal)throw Error("false accept");return count;}
  const [d,side]=h===0?plan[0]:[plan[0],null];if(seen.includes(d))throw Error("reread");
  const on=set.has(d)?1:0;let out=0;
  for(const [v,err] of [[on,0],...(!spent?[[kind==="lie"?1-on:2,1]]:[])]){
   if((v===1&&kind==="erase")||(v===1&&h===1)){if(ideal)throw Error("false reject");out=Math.max(out,count+1);continue;}
   const branch=(v===2||v===1)?side:plan.slice(1);
   out=Math.max(out,walk(branch,k,h||+(v!==0),spent||err,[...seen,d],count+1));
  }
  return out;
 }
 return walk(tree,kind,0,0,[],0);
}
for(const [kind,T,B] of [["erase",E,5],["lie",L,8]])
 for(const row of [[],...A])if(check(row,T,kind,!row.length)>B)throw Error("depth");
if(adaptive(A,211,5,"erase")||adaptive(A,510,7,"lie"))throw Error("lower bound");
if(Math.max(...A.map(a=>a[2]))!==212)throw Error("endpoint");
```
