# Every switch 12-cycle has primitive or zero label change

The [single-cycle rounding theorem](./hardy_hoffman_singleton_decagon_triangle_filling_20261212.md) now covers every cycle of length at most 12 in the Hoffman–Singleton switch graph. In particular, if a nonnegative rational triangle filling of mass at most six has support with at most one independent state cycle, it can be made integral. This does not exclude a hole from support with two or more independent cycles. [The mass-five theorem](https://github.com/eliottcassidy2000/math/commit/15b34462311686d7dceeeae078ed9ea659dee153) already covers all state supports of its size, not just this route.

For a cycle, write its label step as the multiset difference of retained edges on alternate switch edges. Forgetting retained labels leaves a bipartite flow, and one cycle leaves an interval with integer endpoints for its alternating parameter. A primitive label step forces that parameter to be integral by Bézout; a zero step permits choosing an integer endpoint.

## Exact 12-cycle certificate using root and midpoint symmetry

The [physical graph automorphisms are transitive on switch states, with seven stabilizer orbits](./hardy_hoffman_singleton_switch_reconstructs_moore_graph_20261212.md). Fix the root at state zero. The vertex opposite the root on a 12-cycle is on the same parity side; it lies in one of three nontrivial stabilizer orbits, of sizes 90, 72, 12. Their representative indices in the replay are 3, 22, 35. For each representative, enumerate the simple length-six paths from the root to it. An unordered pair with disjoint interiors gives a 12-cycle, and every cycle with that midpoint is counted once. Chords do not affect the test.

| Midpoint orbit size | Paths to representative | Cycles at representative | Zero label steps | Nonprimitive, nonzero steps |
| ---: | ---: | ---: | ---: | ---: |
| 90 | 3360 | 4389908 | 8 | 0 |
| 72 | 3420 | 4658020 | 10 | 0 |
| 12 | 3180 | 3999930 | 0 | 0 |

Thus 13,047,858 tested representative cycles cover all 778,468,320 cycles through the root; 1,440 of those have zero label step. The zero counts are included to distinguish a label-preserving move from an ambiguous nonprimitive step. This is an exact finite result about the actual Hoffman–Singleton chart.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const adj=H.map(xs=>xs.reduce((a,v)=>a|1n<<BigInt(v),0n)), all=(1n<<50n)-1n, vb=Array.from({length:50},(_,i)=>1n<<BigInt(i)), vm=new Map(vb.map((x,i)=>[x,i]));
const edgeIds=new Map(E.map(([a,b],i)=>[50*a+b,i])), mid=new Map(M.map(([m],i)=>[m,i]));
const U=M[0][1],map=Array(50).fill(-1),callsIso={n:0},autos=[];
function go(c,live){
 callsIso.n++;
 if(!live){autos.push(map.slice());return;}
 let best=51,j0=-1;
 for(let R=live;R;R&=R-1n){let j=vm.get(R&-R),num=pc(c[j]);if(!num)return;if(num<best){best=num;j0=j;if(num===1)break;}}
 let rest=live^vb[j0];
 for(let cand=c[j0];cand;cand&=cand-1n){let v=cand&-cand,j=vm.get(v),d=c.slice();map[j0]=j;
  for(let R=rest;R;R&=R-1n){let l=vm.get(R&-R);d[l]&=((adj[j0]&vb[l])?adj[j]:(all^adj[j]))&~v;}
  go(d,rest);
 }
 map[j0]=-1;
}
go(vb.map(x=>x&U?U:all^U),all);
const done=new Set(),orbits=[];
for(let i=0;i<350;i++)if(!done.has(i)){
 const O=new Set();
 for(const p of autos){let m=0n;for(const j of S[i]){let [u,v]=E[j].map(x=>p[x]);if(u>v)[u,v]=[v,u];m|=bits[edgeIds.get(50*u+v)];}O.add(mid.get(m));}
 for(const a of O)done.add(a);
 orbits.push({rep:i,size:O.size,tag:[pc(M[0][0]&M[i][0]),pc(M[0][1]&M[i][1])]});
}
const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[[j,I.get(a&c)]]:[]));
const dist=(target)=>{const d=Array(350).fill(-1),q=[target];d[target]=0;for(let k=0;k<q.length;k++)for(const [v] of sw[q[k]])if(d[v]<0){d[v]=d[q[k]]+1;q.push(v);}return d;};
const rootDist=dist(0), hs=(x,y)=>y?hs(y,x%y):x, ds=new Int8Array(175),summary=[];
for(const {rep:t,size} of orbits){
 if(!t||rootDist[t]%2)continue;
 const dd=dist(t),used=new Uint8Array(350),paths=[],vs=[],es=[];
 function dfs(u){
  if(vs.length===6){if(u===t)paths.push([...vs.slice(0,5),...es]);return;}
  for(const [v,e] of sw[u])if(!used[v]&&dd[v]<=5-vs.length){used[v]=1;vs.push(v);es.push(e);dfs(v);es.pop();vs.pop();used[v]=0;}
 }
 used[0]=1;dfs(0);
 let ct=0,z=0,np=0,npi=0,example=null;
 for(let i=0;i<paths.length;i++)for(let j=i+1;j<paths.length;j++){
  const a=paths[i],b=paths[j];let bad=false;
  for(let k=0;k<5&&!bad;k++)for(let l=k%2;l<5;l+=2)if(a[k]===b[l]){bad=true;break;}
  if(bad)continue;
  ct++;
  for(let k=5;k<11;k++){const c=k%2?1:-1;ds[a[k]]+=c;ds[b[k]]-=c;}
  let g=0;for(let k=5;k<11;k++){g=hs(g,Math.abs(ds[a[k]]));g=hs(g,Math.abs(ds[b[k]]));}
  for(let k=5;k<11;k++){ds[a[k]]=0;ds[b[k]]=0;}
  if(!g)z++;if(g<=1)continue;np++;
  const cyc=[0,...a.slice(0,5),t,...b.slice(0,5).reverse()];
  if(cyc.every(v=>sw[v].filter(([u])=>cyc.includes(u)).length===2)){npi++;if(!example)example={cyc,a:a.slice(5),b:b.slice(5),g};}
 }
 summary.push({t,size,dist:rootDist[t],paths:paths.length,ct,z,np,npi,example});
}
console.log(summary);
if(JSON.stringify(summary.map(x=>[x.size,x.paths,x.ct,x.z,x.np]))!==JSON.stringify([[90,3360,4389908,8,0],[72,3420,4658020,10,0],[12,3180,3999930,0,0]]))throw Error('12-cycle certificate');
```
