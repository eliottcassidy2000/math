# The colored hexagon span has no two-cycle nonnegative holes

Complement the [small-mass normality proof](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f) and [unicyclic label-chart results](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862) with a statement for switch supports, independent of mass.

In the Hoffman–Singleton switch graph, associate to an oriented hexagon its alternating vector of physical-edge label counts. All coordinates are \(0,\pm1\). Among the 107,625 physical hexagons there are 84,000 nonzero parity signatures, of which 21,000 are shared by two hexagons and the rest are unique. Whenever two nonzero signatures coincide modulo 2, their actual integer vectors coincide up to sign. Hence **any pair of rationally independent hexagon vectors spans a primitive lattice**. In a cactus switch support (each edge lies in at most one cycle), if all the cycles are hexagons and their label vectors have total rank at most two, then every nonnegative rational triangle filling with integral chart margins has a nonnegative integral filling on that same support. In particular this applies to any two hexagons that are disjoint or meet at just one vertex, with any tree attachments, and at every mass. It does not claim normality for arbitrary supports or for three independent directions.

## The exact cactus reduction

Fix a two-parity state support, viewing triangles as edges with a third-chart label. The nonnegative integer flow of given integer state degrees exists whenever the rational one does, by integrality of bipartite flow; the third chart is not imposed yet. From such an integral baseline all state-preserving adjustments are sums of alternating cycle flows, one per cactus cycle. Those cycles have disjoint edges. Thus the edge nonnegativity inequalities are independent intervals \([a_i,b_i]\) for the cycle parameters, with integer endpoints; bridge values stay fixed. The third chart asks for \(\sum_i t_i d_i=z\) with \(z\) integral and \(d_i\) the signed label difference of cycle \(i\).

In a vertex of the resulting box slice, the \(d_i\) with \(a_i<t_i<b_i\) must be linearly independent (otherwise a small kernel motion fits in both directions). Subtract the other, integral endpoint contributions. If every independent subfamily of directions spans a primitive lattice in the label lattice, the remaining coefficients are integers. This supplies an integral filling, not just a signed one. Conversely a nonsaturated independent subfamily produces a hole when the available support is restricted to those cycles: choose the baseline alternating 0 and 1 on every such cycle for intervals \([0,1]\), and use an integer point in the half-open parallelepiped that does not belong to their generated lattice. Even if the cycles share a single articulation vertex, the state margins add and the intervals remain independent.

For the Hoffman–Singleton rank-two case, a nonzero vector is primitive since its coordinates are \(0,\pm1\). Any nonzero \(2\times2\) minor of a pair of such vectors has absolute value at most two; if the pair is independent mod 2, an odd minor is therefore a unit. Rationally independent pairs are independent mod 2 by the exact parity census. This gives all the required primitive subfamilies.

## Exact replay

The code rebuilds the [physical switch](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d), enumerates each hexagon once, and compares both signs for each repeated parity key. Vertices and labels remain physical; this does not infer a signed direction from an unmarked cycle length.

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

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");

const adj=Array.from({length:350},()=>[]), lookup=Array.from({length:350},()=>new Int16Array(350).fill(-1));
for(const [u,v,e] of F){adj[u].push([v,e-350]);adj[v].push([u,e-350]);lookup[u][v]=lookup[v][u]=e-350;}
const G=new Map();let cycles=0, tries=0,found=null,total=0,vmax=0;
function check(path, labels){
 cycles++;
 let x=0n;const d=new Map();
 for(let i=0;i<6;i++){const e=labels[i];x^=1n<<BigInt(e);d.set(e,(d.get(e)||0)+(i%2?-1:1));}
 vmax=Math.max(vmax,...[...d.values()].map(Math.abs));if(!x||[...d.values()].every(v=>!v))return;
 const g=G.get(x)||[];
 const mask=path.reduce((s,i)=>s|(1n<<BigInt(i)),0n);
 for(const o of g){
  
  tries++;
  if([...d].every(([i,v])=>v===(o.d.get(i)||0))&&[...o.d].every(([i,v])=>v===(d.get(i)||0)))continue;
  if([...d].every(([i,v])=>v===-(o.d.get(i)||0))&&[...o.d].every(([i,v])=>v===-(d.get(i)||0)))continue;
  const A=new Set([...o.labels,...labels]), p=[...o.path,...path];total++;
  found=[o.path,o.labels,path,labels,[...o.d],[...d]];return;
 }
 g.push({mask,path,labels,d});G.set(x,g);
}
for(let root=0;root<350&&!found;root++)if(par[root]===0){
 (function dfs(p,l){
  if(found)return;
  if(p.length===6){const a=lookup[p.at(-1)][root];if(a>=0&&p[1]<p.at(-1))check(p,[...l,a]);return;}
  for(const [v,e] of adj[p.at(-1)])if(!p.includes(v)&&(par[v]||v>root))dfs([...p,v],[...l,e]);
 })([root],[]);
}
const hist={}; for(const a of G.values())hist[a.length]=(hist[a.length]||0)+1;console.log(cycles,G.size,tries,total,vmax,hist);
```
