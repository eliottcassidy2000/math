# A finite potential certifies every optimal cycle on wheel 105

The [defect-budget recurrence](https://github.com/eliottcassidy2000/math/blob/b177654e4bd625839b1a3891bbe56eefe244c6fc/research/gilbreath-wheel-105-exact-defect-density.md) gives F_(b+4)=F_b+105 for b≥16. The [critical-cycle normal form](https://github.com/eliottcassidy2000/math/blob/41615b6dcc5f5b7c1a48e46a2fe8fee87d2e186e/research/gilbreath-odd-wheel-polynomial-transient-critical-cycle-normal-form.md) suggests extracting a potential on the original signed graph, without building its dense strobe. Both views connect exactly.

Take H(v)=Σ_(b=16)^19 F_b(v). At any edge v→w, the recurrence gives F_b(v)≥1+F_(b−c(v))(w), where c(v) is 1 if the source label is bad and 0 otherwise. Summing over b, the budget shift telescopes by the established period:
```
H(v) − H(w) ≥ 4 − 105 c(v).
```
Here F_15=F_19−105 is *not* required: equivalently use the layer sum over b=17,…,20 instead, so the first shift uses F_16 and the telescope uses F_20−F_16=105. The two layer sums differ by the common constant 105, so define the same edge slack. Thus long paths pay at least slope 4/105 with bounded endpoint error, and **a cycle is optimal exactly when all its edges have zero slack**.

## Exact core

Replay on the original graph gives H between 1417 and 2198 (spread 781). Peeling zero-slack edges with no live predecessor or successor leaves **one strongly connected component: 802 states, 812 directed edges, 44 bad-label states** (counting distinct edges, not duplicate signs at a zero phase). Its cyclicity, the gcd of all directed cycle lengths, is **210**. Thus every optimal cycle has length a multiple of 210, not 105, and every 210-step optimal cycle has eight bad labels. The exhibited 210-step cycle already proves the minimum period is attained. The ten extra directed edges over the state count show that the core is not just a unique periodic cycle. This classifies the states on slope-optimal cycles; it does not compute a minimum transient for each named pair.

Use Tarjan's SCC algorithm after peeling, and compute cyclicity by taking the gcd of the differences dist(v)+1−dist(w) over the core's directed edges for a BFS distance from one core vertex. For a strongly connected digraph these differences have the same gcd as cycle lengths, by telescoping in one direction and appending a common return path in the other.

## Replay (including the budget recurrence)

```js
let out;
function audit() {
const D=105,Q=D*D,N=D*Q,u=Array.from({length:D},(_,x)=>+(x%3!==0&&x%5!==0&&x%7!==0));
const A=new Int32Array(N),B=new Int32Array(N),indeg=new Uint8Array(N),live=new Int32Array(N),dead=new Int32Array(N);let nl=0,nd=0;
for(let i=0;i<N;i++){
 const c=((i/Q|0)+1)%D,g=(i/D|0)%D,x=i%D;
 for(let s of [-1,1]){const h=(g+D+s*c)%D,a=(x+h)%D,j=(c*D+h)*D+a;(s<0?A:B)[i]=j;if(u[x]&&u[a])indeg[j]++;}
 if(u[x])live[nl++]=i;else dead[nd++]=i;
}
const top=new Int32Array(nl);let length=0;for(let k=0;k<nl;k++)if(!indeg[live[k]])top[length++]=live[k];
for(let k=0;k<length;k++)for(let j of [A[top[k]],B[top[k]]])if(u[j%D]&&--indeg[j]===0)top[length++]=j;
if(length!==nl)throw Error('clean cycle');
let old=new Uint32Array(N),cur=new Uint32Array(N);const W=[],snap=[];let hit=null;
for(let b=0;b<=32;b++){
 let max=0;
 for(let k=0;k<nd;k++){const i=dead[k];cur[i]=b?1+Math.max(old[A[i]],old[B[i]]):0;if(cur[i]>max)max=cur[i]}
 for(let k=nl-1;k>=0;k--){const i=top[k];cur[i]=1+Math.max(cur[A[i]],cur[B[i]]);if(cur[i]>max)max=cur[i]}
 W.push(max);
 if(b>=4){let prev=snap[b%4], delta=max-W[b-4], valid=true;for(let i=0;i<N;i++)if(cur[i]!==prev[i]+delta){valid=false;break;}
 if(valid){snap[b%4]=cur.slice();hit=[b-4,b,delta];break;}}
 snap[b%4]=cur.slice();
 [cur,old]=[old,cur];
}

const H=new Int32Array(N);let lo=1e9,hi=-1e9;
for(let i=0;i<N;i++){H[i]=snap.reduce((s,a)=>s+a[i],0);lo=Math.min(lo,H[i]);hi=Math.max(hi,H[i]);}
const next=[new Int32Array(N).fill(-1),new Int32Array(N).fill(-1)],pred=new Uint8Array(N),out=new Uint8Array(N);let edges=0;
for(let i=0;i<N;i++)for(let j=0;j<2;j++){
 const t=(j?B:A)[i],slack=H[i]-H[t]-(u[i%D]?4:-101);
 if(slack<0)throw Error("dual");if(!slack&&next[0][i]!==t){next[j][i]=t;edges++;pred[t]++;out[i]++;}
}
const X=new Int32Array(N).fill(-1),Y=new Int32Array(N).fill(-1);
for(let i=0;i<N;i++)for(const t of next.map(a=>a[i]))if(t>=0){if(X[t]<0)X[t]=i;else if(Y[t]<0)Y[t]=i;else throw Error("extra incoming");}
const q=new Int32Array(N),gone=new Uint8Array(N);let z=0;
const add=i=>{if(!gone[i]){gone[i]=1;q[z++]=i}};
for(let i=0;i<N;i++)if(!pred[i]||!out[i])add(i);
for(let k=0;k<z;k++){const i=q[k];for(const t of next.map(a=>a[i]))if(t>=0&&!--pred[t])add(t);for(const t of [X[i],Y[i]])if(t>=0&&!--out[t])add(t)}
let active=0,maxout=0,cEdges=0,activeBad=0;const lens={};
for(let i=0;i<N;i++)if(!gone[i]){active++;cEdges+=out[i];maxout=Math.max(maxout,out[i]);activeBad+=!u[i%D];}

const ids=new Int32Array(N).fill(-1),arr=new Int32Array(active);let m=0;for(let i=0;i<N;i++)if(!gone[i]){arr[m]=i;ids[i]=m++;}
const graph=[...arr].map(i=>next.map(a=>a[i]).filter(j=>j>=0&&!gone[j]).map(j=>ids[j]));
const reg=new Int32Array(m).fill(-1),low=new Int32Array(m),inS=new Uint8Array(m),S=[],groups=[];let stamp=0;
function visit(i){reg[i]=low[i]=stamp++;S.push(i);inS[i]=1;for(const j of graph[i]){if(reg[j]<0){visit(j);low[i]=Math.min(low[i],low[j]);}else if(inS[j])low[i]=Math.min(low[i],reg[j]);}
if(reg[i]===low[i]){const G=[];for(;;){const k=S.pop();inS[k]=0;G.push(k);if(k===i)break;}groups.push(G);}}
for(let j=0;j<m;j++)if(reg[j]<0)visit(j);
const cyc=groups.filter(G=>G.length>1||graph[G[0]].includes(G[0])).map(G=>{const T=new Set(G);return [G.length,G.reduce((h,i)=>h+graph[i].filter(j=>T.has(j)).length,0),G.filter(i=>!u[arr[i]%D]).length]});
const dist=new Int32Array(m).fill(-1), walk=[0];dist[0]=0;let period=0;const gcd=(a,b)=>b?gcd(b,a%b):a;for(let j=0;j<walk.length;j++)for(const k of graph[walk[j]]){if(dist[k]<0){dist[k]=dist[walk[j]]+1;walk.push(k)}else period=gcd(period,Math.abs(dist[walk[j]]+1-dist[k]));}return {period,hit,lo,hi,spread:hi-lo,edges,active,cEdges,activeBad,maxout,cyc,transient:m-cyc.reduce((s,x)=>s+x[0],0)};
}
out=audit();
if(out.period!==210||out.spread!==781||String(out.cyc)!=="802,812,44"||out.transient!==0)throw Error(JSON.stringify(out));
console.log(out);
```

This is for a fixed modular ramp, not actual consecutive-prime gaps.
