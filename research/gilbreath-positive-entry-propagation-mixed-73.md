# Propagate positive source gaps before closing the mixed Gilbreath reader

The [74-read result](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md) imposes source positivity at the end of a two-sided color pass. Move it to the start of that pass, with the same sixteen measured rows and the same ten paired sweeps. Applying the [26-state reader](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md) to the resulting independent source intervals gives an exact optimum of **73 reads**, e.g. **24 prime anchors and 49 individually read gaps**. Every anchor count 21 through 43 occurs at cost 73. Waiting to impose positivity until the end gives 74 with exactly the same optimizer. No two-row shortcut is used.

The extra constraint is just that an entry of residue zero modulo 8 must be at least 8, not zero, since consecutive primes strictly increase. Later rows may contain true zeros, so their lower endpoints are unchanged. Propagating that entry restriction before tightening preserves every genuine value, by the same per-gate consistency proof as the two-sided result. It can narrow other source intervals through shared descendants; clipping just one interval afterward does not do that. The corrected reverse allowances are still computed by the original one-level directed test. The reader prices anchors after subtracting the new lower representative in each source interval; all relevant quotient thresholds remain at most 3.

This shows an exact optimum for the specified interval pass and mixed read model. It is not an optimum over alternative arithmetic certificates, and the mod-8 colors are still measured inputs.

## Replay

This composes the same interval update and capped multiset state machine, checking the published baseline and the full new anchor split range.

```js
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
function tighten(C,depth,passes,early){
 const U=C.slice(0,depth+1).map(row=>Int16Array.from(row,c=>36-((36-c)&7))),
       L=C.slice(0,depth+1).map(row=>Int16Array.from(row));
 if(early)for(let i=0;i<L[0].length;i++)if(!L[0][i])L[0][i]=8;
 function sweep(t){
 const A=L[t-1],B=U[t-1],D=L[t],E=U[t],x=C[t-1],y=C[t];let n=0;
 for(let i=0;i<y.length;i++){
  const j=i+1,c=y[i],a=A[i],b=B[i],u=A[j],v=B[j],d=D[i],e=E[i];
  const plus=((x[i]-x[j])&7)===c&&Math.max(d,a-v)<=Math.min(e,b-u),
      minus=((x[j]-x[i])&7)===c&&Math.max(d,u-b)<=Math.min(e,v-a);
  if(!plus&&!minus)throw Error("empty gate");
  let lo,hi;
  lo=Math.max(a,Math.min(plus?u+d:99,minus?u-e:99));hi=Math.min(b,Math.max(plus?v+e:-99,minus?v-d:-99));
  if(lo!==a||hi!==b){A[i]=lo;B[i]=hi;n++;}
  lo=Math.max(u,Math.min(plus?a-e:99,minus?a+d:99));hi=Math.min(v,Math.max(plus?b-d:-99,minus?b+e:-99));
  if(lo!==u||hi!==v){A[j]=lo;B[j]=hi;n++;}
  lo=Math.max(d,Math.min(plus?a-v:99,minus?u-b:99));hi=Math.min(e,Math.max(plus?b-u:-99,minus?v-a:-99));
  if(lo!==d||hi!==e){D[i]=lo;E[i]=hi;n++;}
 }return n;
 }
 let changes=[];
 for(let k=0;k<passes;k++){let n=0;for(let t=1;t<=depth;t++)n+=sweep(t);for(let t=depth;t>=1;t--)n+=sweep(t);changes.push(n);if(!n)break;}
 return {U,L,changes};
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
}

const {c,a,A}=raw();
function go(d,p,early){
 const {U,L,changes}=tighten(c,d,p,early); const l=L[0],u=U[0];
 for(let i=0;i<a.length;i++)l[i]=Math.max(l[i],(a[i]&7)||8);
 if(a.some((x,i)=>l[i]>x||u[i]<x||(x>>3)>A[i]))throw Error("bad");
 const need=a.map((x,i)=>+((u[i]>>3)>A[i])),allow=a.map((x,i)=>A[i]-(l[i]>>3)),q=a.map((x,i)=>(x-l[i])/8);
 const r=lin(need,allow,q);
 return {d,p,early,changes,best:r.best,counts:r.counts,suffix:r.suffix,anchors:r.path.length,gaps:r.best-r.path.length};
}
const baseline=go(16,10,false), improved=go(16,10,true);
if(baseline.best!==74||improved.best!==73||improved.anchors!==24||improved.gaps!==49||
 improved.counts.join()!==Array.from({length:23},(_,i)=>i+21).join())throw Error(JSON.stringify(improved));
```
