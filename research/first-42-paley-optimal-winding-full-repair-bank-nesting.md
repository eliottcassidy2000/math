# Optimal Paley winding and full-repair banks do not generally nest

The [two sparse frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/102686e568093f3996985530d657ee045faf54b3/concepts/guarded-computation/paley-seven-torus-exact-sparse-physical-edge-banks.md) minimize reads for either the two windings or all edge values of a closed integer cochain. Here we test which optimal full banks contain an optimal winding bank.

| Required distance | Full reads | Number of optimal full banks by number of optimal winding subbanks |
|---:|---:|:---|
| 1 | 8 | zero: 42189; one: 8232 |
| 2 | 9 | zero: 385 |
| 3 | 13 | zero: 462; one: 84 |
| 4 | 15 | one: 42 |
| 5 | 20 | two: 21 |
| 6 | 21 | one: 1 |

Distance d tolerates t wrong physical reports and s visible erasures when 2t+s<d. At the clean level every five-edge optimal winding bank extends to exactly 196 optimal full banks. With one erasure, however, no nine-edge optimal full bank contains an eight-edge optimal winding bank. With one wrong physical read, a one-read extension is possible for exactly 84 of the 546 optimal full banks.

## Clean characterization

An optimal eight-edge full bank is the complement of a dual spanning tree. Every integer read vector extends uniquely by solving the dual conservation equations on the missing tree, one leaf at a time. The primal read graph is connected (otherwise a potential constant on read components supplies a nonzero unread gradient). A connected eight-edge graph on seven vertices has cycle rank two.

A missing bridge read can be repaired up to an exact gradient: changing its value alone on this bank is an exact gradient, as demonstrated by a potential taking one constant value on each side of that bridge. Its unique extension therefore does not change either winding. Dropping any one nonbridge read instead hides the extension of a vector supported on that edge alone. Some cycle of the primal bank contains that edge, so its nonzero period proves a nonzero winding. Thus the nonbridge core is the unique smallest winding subbank, even if it is not globally optimal. The numbers of full banks with core sizes 5,6,7,8 are 8232, 22785, 15372, 4032.

A clean optimal five-edge winding bank must have primal cycle rank at least two, since gradients are always ignored and the winding values have rank two. The only simple five-edge graph with cycle rank at least two is a diamond on four vertices plus isolates. Adding three reads must connect its four components by a tree, and suffices: the winding readings determine closed cochains up to gradients and the connected bank then fixes all edge values. In the resulting weighted K4 on components an edge incident to the large component has four possible physical choices. A Prüfer word of length two contributes weight 4^(1 + number of copies of that component), giving 4·(4+1+1+1)^2=196. Each eight-edge full bank has at most one smallest winding core, so the first nested count is 42·196.

## Why the one-erasure levels never nest

For a distance-two nine-read full bank, the 12 unread dual edges form a forest with two components. They must be induced trees: a retained edge within one component would complete a cycle with only one retained edge. Contract the two trees to obtain parallel edges. Fix any retained edge e. The two-edge circuits using e with each other retained edge lift to a cycle basis of the dual. If none of them carried nonzero winding, then all dual cycles would have zero winding. Hence at least one essential cycle uses e and just one other retained edge. Deleting e defeats winding distance two. This explains nonnesting without searching the 385 banks.

For the higher-distance lines we check the full collection of simple dual cycles and its essential subcollection. This is not the [weaker-bank gluing problem](https://github.com/eliottcassidy2000/math/blob/540b53786a8fd6f1f9bb95c9d62348f0dea4cd7f/research/paley-seven-period-noise-optimal-bank-gluing.md), which joins two winding banks to obtain a stronger winding bank.

## Replays

```js
const clean=()=>{
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}


const M=(1<<21)-1, ends=E.map((_,e)=>f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0));
function forest(mask,edges,n){
 const p=Array.from({length:n},(_,i)=>i);
 const root=i=>{while(p[i]!==i)i=p[i];return i;};
 for(let z=mask;z;z&=z-1){const i=31-Math.clz32(z&-z),[a,b]=edges[i];const x=root(a),y=root(b);if(x===y)return false;p[x]=y;}
 return true;
}
function connected(mask){
 let r=1,old=0;
 while(r!==old){old=r;for(let z=mask;z;z&=z-1){const [a,b]=E[31-Math.clz32(z&-z)];const t=(1<<a)|(1<<b);if(r&t)r|=t;}}
 return r===127;
}
let H={},opt=[];
for(let u=(1<<8)-1;u<=M;){if(forest(M^u,ends,14)){
 if(!connected(u))throw Error("disconnected");
 let c=0;for(let z=u;z;z&=z-1)c+=connected(u^(z&-z));H[c]=(H[c]??0)+1;
 if(c===5)opt.push(u);
}
const b=u&-u,v=u+b;u=v|(((v^u)>>>2)/b);}
return {H,opt:opt.length};

};
const noisy=()=>{
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}

const T=[V(0,1,2),V(0,2,4)], C=[];
function walk(root,u,path,seen,mask,w0,w1){
 for(const [v,e] of adj[u]){
  const t=s[u]*f[u][e], m=mask|(1<<e), a=w0+t*T[0][e], b=w1+t*T[1][e];
  if(v===root&&path.length>=3&&path[1]<u){C.push([m,a,b]);}
  else if(v>root&&!(seen>>v&1))walk(root,v,[...path,v],seen|1<<v,m,a,b);
 }
}
for(let i=0;i<14;i++)walk(i,i,[i],1<<i,0,0,0);
const pop=new Uint8Array(1<<21);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const all=C.map(x=>x[0]); const pr=C.filter(([m,a,b])=>a||b);
const gcd=(x,y)=>y?gcd(y,x%y):x;
if(pr.some(([m,a,b])=>gcd(Math.abs(a),Math.abs(b))!==1))throw Error("nonprimitive");
C.splice(0,C.length,...pr.map(x=>x[0]));
const h={};for(const m of C)h[pop[m]]=(h[pop[m]]||0)+1;C.sort((a,b)=>pop[a]-pop[b]);


const mod=[[],[],[9,8],[13,12],[15,15],[20,19],[21,21]];
const ans=[];
for(let d=2;d<=6;d++){
 const [full,wind]=mod[d], g={};
 for(let u=(1<<full)-1;u<1<<21;){
  if(all.every(m=>pop[m&u]>=d)){
   let hits=0;
   if(full===wind)hits=+C.every(m=>pop[m&u]>=d);
   else for(let z=u;z;z&=z-1){const v=u^(z&-z);if(C.every(m=>pop[m&v]>=d))hits++;}
   g[hits]=(g[hits]??0)+1;
  }
  const b=u&-u,v=u+b;u=v|(((v^u)>>>2)/b);
 }
 ans.push([d,g]);
}
return ans;

};
if(JSON.stringify(clean())!=="{\"H\":{\"5\":8232,\"6\":22785,\"7\":15372,\"8\":4032},\"opt\":8232}" ||
 JSON.stringify(noisy())!=="[[2,{\"0\":385}],[3,{\"0\":462,\"1\":84}],[4,{\"1\":42}],[5,{\"2\":21}],[6,{\"1\":1}]]")throw Error("nesting census");
```
