# Named 31-site reserve: the saturated (50,45,45) branch at 140 is impossible

The [inventory census](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md) leaves four deficiency profiles for 140. The [prior outside-clock search](./shannon-named-steiner-140-excludes-three-four-eight.md) eliminates (47,48,45). This note eliminates the other boundary profile (50,45,45), in all three physical cyclic assignments. It leaves (48,46,46) and (47,47,46) and does not rule out 140 overall.

Normalize the start of the minimum-exponent edge of the saturated clock X to 0. Its leave is one of the 24 rainbow pentagons. All five edges are singleton ports, since the mixed type counts are (0,10,5) in clock order. Each named port forces one mixed triangle, with the other two edges in clock Z. Reject a collision among those ten Z edges. Then exactly 300 edges remain, all in the two unsaturated clocks Y and Z. The allowable remaining blocks are their progression triangles and named YYZ triangles. Search for exact coverage with exactly ten additional mixed blocks. That quota forces 45 progressions in each remaining clock by counting edges by color. No unproved clock symmetry was used: the normalization translates within each physical assignment, and all three assignments are tested separately.

| Saturated step unit | Pair-disjoint forced pentagons | Exact-cover nodes |
| ---: | ---: | ---: |
| 1 | 11 | 662,506 |
| 3 | 8 | 1,242,104 |
| 5 | 18 | 373,736 |

No branch survives. Each search node chooses an uncovered edge of lowest remaining incidence and tries each still available block covering it. The maintained incidence counts are changed only when a block first becomes blocked or is finally unblocked. The mixed quota can prevent a currently available block from being chosen; not using that quota when selecting the branch edge can cost time but cannot drop any solution. All selected blocks are edge-disjoint by construction. Since each saturated leave is an actual maximum progression packing, the test is at least as permissive as the original completion problem, and its failure suffices.

```js
const reps=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
const N=31,M=x=>(x%31+31)%31,A=[1,3,5], E=[], ids=Array.from({length:31},()=>[]),V=A.map((a,c)=>Array.from({length:5},(_,i)=>Array.from({length:31},(_,s)=>{let t=M(s+a*2**i),id=E.length;E.push({s,t,c});ids[s][t]=ids[t][s]=id;return id;})));
const edges=([a,b,c])=>[ids[a][b],ids[b][c],ids[c][a]], mixed=A.map(()=>[]), ports=new Map;
for(const P of reps)for(let j=0;j<31;j++){const p=P.map(v=>M(v+j)),es=edges(p),cs=es.map(e=>E[e].c),c=cs.find(a=>cs.filter(b=>a===b).length===2),q=es.find(e=>E[e].c!==c);if(ports.has(q)||E[q].c!==(c+1)%3)throw Error("bank");const o={p,es,q,m:1};ports.set(q,o);mixed[c].push(o);}
const AP=A.map((_,c)=>V[c].flat().map(e=>{const {s,t}=E[e],p=[s,t,M(2*t-s)];return {p,es:edges(p),m:0};}));
const allOrders=[];function ord(l,r){if(!r.length){allOrders.push(l);return;}for(const i of r)ord([...l,i],r.filter(j=>i!==j));}ord([0],[1,2,3,4]);
function run(){
const stats=[];for(let x=0;x<3;x++){
let y=(x+1)%3,z=(x+2)%3, records=[],nodesTotal=0;for(const order of allOrders){
 let t=0,H=[];for(const i of order){H.push(V[x][i][t]);t=M(t+A[x]*2**i);}
 const covered=new Uint8Array(465);for(const e of V[x].flat())covered[e]=1;
 const F=H.map(h=>ports.get(h));const side=F.flatMap(o=>o.es.filter(e=>E[e].c!==x));if(new Set(side).size!==10){records.push(0);continue;}
 for(const e of side)covered[e]=1;
 const opts=[...AP[y],...AP[z],...mixed[y]].filter(o=>o.es.every(e=>!covered[e]));
 const by=Array.from({length:465},()=>[]);for(let j=0;j<opts.length;j++)for(const e of opts[j].es)by[e].push(j);
 const ban=new Uint8Array(opts.length), available=Uint8Array.from(by,a=>a.length), picked=[];
 let nodes=0;
 function dfs(n,k){
  nodes++;if(n===0)return k===0;
  let e0=-1,best=6;for(let e=0;e<465;e++)if(!covered[e]&&available[e]<best){best=available[e];e0=e;if(!best)return false;if(best===1)break;}
  for(const j of by[e0])if(!ban[j]){
   const o=opts[j];if(o.m&&!k||!o.m&&n===3*k)continue;
   for(const e of o.es){covered[e]=1;for(const a of by[e])if(ban[a]++===0)for(const b of opts[a].es)available[b]--;}
   picked.push(j);
   if(dfs(n-3,k-o.m))return true;
   picked.pop();
   for(const e of o.es){covered[e]=0;for(const a of by[e])if(--ban[a]===0)for(const b of opts[a].es)available[b]++;}
  }
  return false;
 }
 const good=dfs(300,10);
 records.push(nodes);nodesTotal+=nodes;
 if(good){return {stats,x,order,H,F:F.map(o=>o.p),res:picked.map(j=>opts[j].p),nodes};}
}stats.push({x,nodesTotal,records});}
return {stats};
}
const r=run();
if(r.F||r.stats.map(a=>a.nodesTotal).join()!=="662506,1242104,373736")throw Error("replay mismatch");
console.log(r);
```
