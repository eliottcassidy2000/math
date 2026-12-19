# Positive-source residue closure: 73 mixed reads, with all optimal splits

[Euclid's two-sided observer](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md) propagated interval bounds through 16 rows, then enforced source positivity before pricing the source reads. Enforcing positivity **before** propagation gives **73** paid source reads on the same 8,192-gap tape. Every split with 21 through 43 prime anchors, and no other split, occurs at total 73 for these tightened intervals. One witness has 24 anchors and 49 exact half-gap reads, leaving the suffix after index 4011 unanchored. All measured mod-8 gate colors and cap 36 are still assumed; no prime-wall theorem or true conditional minimum over the full shared fold is claimed.

Before the first gate, a source of color zero starts at 8 rather than 0. Other source colors and all nonsource cells retain the usual representative. A gate tightens each interval through the two possible signed difference equations, taking their hull when both orientations survive. True values are retained under each update. Enforce this for all intersecting gates in the first d rows, to a fixed point. Instead of sweeping every gate after a local change, enqueue only the cell's defining gate and the two gates using it as a parent. Each meaningful endpoint update is by at least 8; bounded cap therefore gives a linear number of updates in the number of sampled cells. The monotone operator has a greatest common fixed point below the initialization, reached by any fair order: every update preserves every fixed point below current bounds, and termination gives a fixed point. This is interval closure, not an exact projection of the joint feasible set.

| Shallow depth | Active-gate evaluations | Optimum after interval closure |
|---:|---:|---:|
| 8 | 140,732 | 74 |
| 16 | 295,821 | 73 |
| 32 | 709,974 | 73 |
| 64 | 1,961,478 | 73 |
| 128 | 4,268,864 | 73 |

The final pass uses the [26-state budget scan](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md) with the new named lower baselines. The actual source gaps are checked to lie in the inferred intervals and to satisfy the directed allowances. The graph for the source budget needs no two-row sign shortcut.

Archive connections: [marked witness selection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) keeps the exact place where a value is known; [first crossing and the shortest-path deque](https://github.com/eliottcassidy2000/math/blob/ba7dbff2c6ca051aa63ae0818c4acbf7a93f33ba/research/rule126-transport-frontier-linear-prefix-deque.md) suggests processing only affected states; [the Gilbreath guard retiming proof](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggests retaining the actual overlap support rather than just how many updates it takes.

## Standalone replay

```js
const result=(()=>{

function raw(K=8192){
const sv=new Uint8Array(85000),p=[];for(let n=2;p.length<K+2;n++)if(!sv[n]){p.push(n);for(let j=n*n;j<sv.length;j+=n)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),c=[Uint8Array.from(a,x=>x&7)],b=a.slice();
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){b[i]=Math.abs(b[i]-b[i+1]);row[i]=b[i]&7;}c.push(row);}
const inf=30000,A=new Int16Array(K).fill(inf);
for(let t=K-1;t>=1;t--){
 const r=c[t],s=c[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));let prev=inf;
 for(let i=0;i<r.length;i++){
  const z=A[i],l=s[i],u=s[i+1],v=r[i];
  A[i]=Math.min(prev,((l-u)&7)===v?z+(v+u-l)/8:inf);
  prev=((u-l)&7)===v?z+(v+l-u)/8:inf;
 }
 A[r.length]=prev;
}
return {c:c.slice(0,129),a,A};
}
function lin(need,allow,q){
 const M=need.lastIndexOf(1)+1,dp=Array(M+1).fill(Infinity),cuts=Array(M+1),P=[0],types=Array(M+1).fill(0n);
 for(let i=0;i<M;i++)P.push(P[i]+need[i]);
 const caps=t=>Array.from({length:4},(_,i)=>Math.floor(t/(i+1)));
 const models=[0,1,2,3,4].map(t=>{
  const C=t===4?[0,0,0,0]:caps(t),stride=[1];for(let i=0;i<4;i++)stride.push(stride[i]*(C[i]+1));
  const states=Array.from({length:stride[4]},(_,s)=>C.map((x,i)=>Math.floor(s/stride[i])%(x+1)));
  const next=states.map((v,s)=>v.map((a,j)=>a<C[j]?s+stride[j]:s));
  const reward=states.map(v=>{let budget=t,c=0;for(let j=0;j<4;j++){const take=Math.min(v[j],Math.floor(budget/(j+1)));c+=take;budget-=take*(j+1);}return c;});
  return {t,next,reward,prev:states.map(()=>[Infinity,-1,0n])};
 });
 dp[0]=0;types[0]=1n;
 for(let j=0;j<M;j++)for(const m of models){
  const {t,next,reward,prev}=m,out=prev.map(()=>[Infinity,-1,0n]);
  if(dp[j]<prev[0][0])prev[0]=[dp[j],j,types[j]]; else if(dp[j]===prev[0][0])prev[0][2]|=types[j];
  const force=need[j]&&allow[j]<t, cost=t===4?need[j]:+(q[j]>0||force);
  for(let s=0;s<prev.length;s++){
   const u=!force&&q[j]>0?next[s][q[j]-1]:s,v=prev[s][0]+cost;
   if(v<out[u][0])out[u]=[v,prev[s][1],prev[s][2]]; else if(v===out[u][0])out[u][2]|=prev[s][2];
  }
  m.prev=out;
  for(let s=0;s<out.length;s++){
   const v=out[s][0]+1-reward[s];
   if(v<dp[j+1]){dp[j+1]=v;cuts[j+1]=[out[s][1],t];types[j+1]=out[s][2]<<1n;}else if(v===dp[j+1])types[j+1]|=out[s][2]<<1n;
  }
 }
 let best=P[M],r=0,counts=1n;
 for(let i=1;i<=M;i++){const v=dp[i]+P[M]-P[i]; if(v<best){best=v;r=i;counts=types[i];}else if(v===best)counts|=types[i];}
 let path=[],i=r;while(i){const [j,t]=cuts[i];path.push([j,i,t]);i=j;}
 return {best,path:path.reverse(),suffix:r,counts:Array.from({length:best+1},(_,i)=>i).filter(i=>counts>>BigInt(i)&1n)};
}function closure(C,d,startPositive=true){
 const N=C[0].length;
 const lo=C.slice(0,d+1).map(r=>Int16Array.from(r)),hi=C.slice(0,d+1).map(r=>Int16Array.from(r,x=>36-((36-x)&7)));
 if(startPositive)for(let i=0;i<N;i++)if(lo[0][i]===0)lo[0][i]=8;
 const marked=new Uint8Array((d+1)*N), queue=new Int32Array(marked.length+1);
 let head=0,tail=0,steps=0;
 function add(t,i){if(t<1||t>d||i<0||i>=N-t)return;const s=t*N+i;if(marked[s])return;
  marked[s]=1;queue[tail++]=s;if(tail===queue.length)tail=0;if(tail===head)throw Error("queue");}
 for(let t=1;t<=d;t++)for(let i=0;i<N-t;i++)add(t,i);
 function touch(t,i){add(t,i);add(t+1,i-1);add(t+1,i);}
 while(head!==tail){
  const id=queue[head++];if(head===queue.length)head=0;marked[id]=0;steps++;
  const t=(id/N)|0,i=id-t*N,j=i+1,R=C[t-1],c=C[t][i];
  const A=lo[t-1],B=hi[t-1],D=lo[t],E=hi[t],a=A[i],b=B[i],u=A[j],v=B[j],f=D[i],g=E[i];
  const plus=((R[i]-R[j])&7)===c&&Math.max(f,a-v)<=Math.min(g,b-u),
        minus=((R[j]-R[i])&7)===c&&Math.max(f,u-b)<=Math.min(g,v-a);
  if(!plus&&!minus)throw Error("empty");
  let x=Math.max(a,Math.min(plus?u+f:99,minus?u-g:99)),y=Math.min(b,Math.max(plus?v+g:-99,minus?v-f:-99));
  if(x!==a||y!==b){A[i]=x;B[i]=y;touch(t-1,i);}
  x=Math.max(u,Math.min(plus?a-g:99,minus?a+f:99));y=Math.min(v,Math.max(plus?b-f:-99,minus?b+g:-99));
  if(x!==u||y!==v){A[j]=x;B[j]=y;touch(t-1,j);}
  x=Math.max(f,Math.min(plus?a-v:99,minus?u-b:99));y=Math.min(g,Math.max(plus?b-u:-99,minus?v-a:-99));
  if(x!==f||y!==g){D[i]=x;E[i]=y;touch(t,i);}
 }
 return {L:lo[0],U:hi[0],steps};
}
const {c,a,A}=raw();
const out=[];
for(const d of [8,16,32,64,128]){
 const {L,U,steps}=closure(c,d,true);
 if(a.some((x,i)=>L[i]>x||U[i]<x||(x>>3)>A[i]))throw Error("bounds");
 const q=Int8Array.from(a,(x,i)=>(x-L[i])/8), B=Int16Array.from(a,(x,i)=>A[i]-(L[i]>>3)),req=Uint8Array.from(a,(x,i)=>+((U[i]>>3)>A[i]));
 const z=lin(req,B,q),res={d,steps,best:z.best,counts:z.counts,anchors:z.path.length,suffix:z.suffix};out.push(res);
}
return out;

})();
if(result.map(x=>x.best).join()!=="74,73,73,73,73"||result[1].counts.join()!==Array.from({length:23},(_,i)=>i+21).join())throw Error("replay");
console.log(result);
```
