# Reading a gateway rather than reconstructing the destination

Use the [single-crossing replay](https://github.com/eliottcassidy2000/math/blob/c78fefa9a0f9da0cd885fcc5722d55b3f4f28b39/research/gilbreath-span-498-one-crossing-optimal-time.md) and the [fixed-question banks](https://github.com/eliottcassidy2000/math/blob/ed4a29bac2dd53b732e4359d9c1778dcbf9b34ef/research/weil_gilbreath_span_498_sharp_residue_read_budgets.md). Destination is known to lie in the 432-vertex new component. The caller reports a fixed bank of its residue coordinates, optionally a trustworthy physical hole. The response is one gateway, not the destination or a whole route. Compare its route time to the best destination-specific single crossing.

| Allowed extra rounds | Clean, no hole | One erasure, no hole | Clean, known hole | One erasure, known hole |
|---|---:|---:|---:|---:|
| 0 | 6 | impossible | 4 | 6 |
| 1 | 2 | 4 | 2 | 3 |
| 2 | 0 | 0 | 0 | 0 |

Exactly one clean four-read bank with a known hole works: {97,101,107,127}. One extra round and one known erasure allow the unique bank {107,127,137}. The clean six-read bank without the hole is uniquely {89,97,101,107,127,137}. Its squared-off difference collision is concrete: in that order extended to the nine-place bank (47,83,89,97,101,107,113,127,137), rows (32,2,65,58,50,40,10,43,106) and (32,2,65,58,74,40,10,43,106) differ only at 101, have identical optimal times of four, and have disjoint sets of optimal gateways. Erase 101 (or omit it from the bank) and exact selection is impossible without the hole. With a trusted hole, another same-time witness at physical offset 302 differs at 89 and 97 and has disjoint optimal gateways; even all nine coordinates cannot tolerate one wrong report for exact selection.

## Proof/replay

For target x and tolerance a, form the set of gateways g with c(g)+d_B(g,x) at most optimum(x)+a. Every report fiber must have a nonempty intersection of these sets, not just pairwise agreement. This condition is sufficient by selecting any common gateway, and necessary because the selector has one response for the entire fiber. Under one erasure, all possible one-coordinate deletions of the bank must separately pass this same test. Monotonicity also covers no erasure. Enumerate the 512 banks and compute integer distances by BFS. In each replay below, a hole is recorded at half its physical offset, which changes none of the equality tests.

Use the state producer from Euler's full closure, as pinned in the prior replay, through the definition of `ind`. Then prepare:
```js
const bank=[47,83,89,97,101,107,113,127,137];
const hole=s=>{const a=Array.from(s,c=>c.charCodeAt(0));
  return pos.get(F^a.reduce((x,y,i)=>x|M[i][y],0n));};
const data={old:states.length,bank,vals:q.map(s=>bank.map(p=>s.charCodeAt(P.indexOf(p)))),holes:q.map(hole),adj:rows.map(row=>row.slice(1).map(m=>[...m.keys()].map(t=>ind.get(t))))};
```
Then run:
```js

const {old,bank,vals,holes,adj}=data;const n=vals.length,G=adj.map(row=>row[0].concat(row[1]));
const bfs=(i)=>{let d=new Int16Array(n).fill(-1),q=[i];d[i]=0;for(let j=0;j<q.length;j++)for(const k of G[q[j]])if(d[k]<0){d[k]=d[q[j]]+1;q.push(k);}return d};
const dd=bfs(0), W=new Map();for(let i=0;i<old;i++)for(const j of adj[i][2])if(j>=old)W.set(j,Math.min(W.get(j)??999,dd[i]+1));
const cost=new Int16Array(n).fill(999);const opts=Array(n).fill(0n);
[...W].forEach(([j,w],k)=>{const d=bfs(j);for(let x=old;x<n;x++){const c=w+d[x];if(c<cost[x]){cost[x]=c;opts[x]=0n;}if(c===cost[x])opts[x]|=1n<<BigInt(k);}});
const pc=[0];for(let i=1;i<512;i++)pc[i]=pc[i>>1]+(i&1);const V=vals.map(v=>String.fromCharCode(...v));const key=(x,mask,h)=>{let s=h?String.fromCharCode(holes[x]):"";for(let k=0;k<9;k++)if(mask>>k&1)s+=V[x][k];return s};
function score(mask,h){const Q=new Map();let moves=true,time=true,allPairs=true,witness;
for(let x=old;x<n;x++){const s=key(x,mask,h),r=Q.get(s);
if(!r)Q.set(s,{g:opts[x],len:cost[x],xx:[x]});
else{r.g&=opts[x];if(!r.g)moves=false;if(r.len!==cost[x])time=false;
for(const y of r.xx)if(!(opts[y]&opts[x]))allPairs=false;r.xx.push(x);}}
return {moves,time,allPairs,groups:Q};}

const minCost=cost.slice();
const candidates=Array.from({length:5},()=>Array(n).fill(0n));
const tab=[...W].map(([j,w])=>[j,w,bfs(j)]);
for(let k=0;k<tab.length;k++){const [j,w,d]=tab[k];for(let x=old;x<n;x++)for(let slack=Math.max(0,w+d[x]-cost[x]);slack<5;slack++) candidates[slack][x]|=1n<<BigInt(k);}
function best(S,e){const B=[...S].filter(a=>!e||Array.from({length:9},(_,k)=>k).every(k=>!(a>>k&1)||S.has(a^(1<<k))));if(!B.length)return ["impossible",[]];const m=Math.min(...B.map(x=>pc[x]));return [m,B.filter(x=>pc[x]===m).map(x=>bank.filter((_,i)=>x>>i&1))]}
const results=[];
for(let delta=0;delta<5;delta++){
 for(let x=old;x<n;x++)opts[x]=candidates[delta][x];
 results.push([false,true].map(h=>{const S=new Set();for(let m=0;m<512;m++)if(score(m,h).moves)S.add(m);return [best(S,false),best(S,true)];}));
}
for(let x=old;x<n;x++)opts[x]=candidates[0][x];
let w0,w1,w2;const mandatory={};
for(let x=old;x<n;x++)for(let y=old;y<x;y++){
 if(cost[x]===cost[y]&&(opts[x]&opts[y]))continue;
 const d=bank.filter((_,i)=>vals[x][i]!==vals[y][i]);
 const row=()=>[[holes[x],cost[x],vals[x]],[holes[y],cost[y],vals[y]]];
 if(d.length===1&&!(opts[x]&opts[y])){w0??=row();if(holes[x]===holes[y])mandatory[d[0]]??=row();}
 if(d.length===2&&holes[x]===holes[y]&&!(opts[x]&opts[y]))w1??=row();
 if(d.length===2&&holes[x]===holes[y]&&cost[x]!==cost[y])w2??=row();
}
const expected=[[6,"impossible",4,6],[2,4,2,3],[0,0,0,0]];for(let t=0;t<3;t++)if(String(results[t].flat().map(x=>x[0]))!==String(expected[t]))throw Error("bank mismatch");console.log({results,w0,w1,w2});

```

This classifies routing information for the particular residue graph. It neither selects actual successive primes nor bounds the prime-2 wall.
