# Exact positive-source diamond closure leaves a 54-read Gilbreath interval model

The [positive one-row source closure](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md) gives a 73-read mixed optimum on the measured 8,192-gap panel. Replacing the **source-domain preprocessing** by exact two-row local supports, while leaving the same original (uncontracted) reverse allowances and interval-based anchor optimizer in place, reduces that optimum to **54**. A fixed point using just the first 16 measured mod-8 rows takes 19 paired sweeps. At cost 54, every anchor count from **11 through 26** occurs, and no other count occurs. Thus, for example, 11 anchors and 43 exact gaps suffice in this model.

This is an exact optimization for this particular interval relaxation, not the smallest conceivable certificate for the panel. [Other forward observers](https://github.com/eliottcassidy2000/math/blob/e5d2adc9b30ea201f746dcdae3043a69c1265cd4/research/gilbreath-21-read-certificate-shared-diamonds-and-one-anchor.md) give smaller certificates by changing the wall test itself. Our gain comes without changing or skipping any reverse gate.

## Local support pass

A domain is a five-bit set over integer representatives of the measured residue in [0,36]. At the source row omit zero. At a two-row diamond enumerate a candidate triple of parents (a,b,d), compute x=|a−b| and y=|b−d| with the **same** actual middle b, then z=|x−y|. Retain a candidate value at any of the six positions exactly when a compatible local tuple uses it. Similarly make one-row support updates. Iterate both kinds of constraint in both scan directions until no support changes. Each operation only deletes impossible values, so every actual cell value remains. No assertion that the local pass gives the full global support is needed, and no equality between z and |a−d| is used.

Project the retained source domains to their minima and maxima. For each anchored block the original reverse allowances require each unknown gap to stay below its own upper allowance. Once exact queried gaps are subtracted, a site in the independent interval relaxation can receive at most its quotient cap or the whole residual total, whichever is smaller. This maximum is attainable in the interval relaxation because the remaining intervals have unit quotient spacing and the observed total is feasible. The [26-state optimizer](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md) therefore gives the exact minimum and tie spectrum for these supplied bounds. It does not use holes inside the source domains.

## Standalone replay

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


function close(C,depth){
 const T=C.slice(0,depth+1).map((row,t)=>Uint8Array.from(row,r=>((1<<(1+Math.floor((36-r)/8)))-1)&((!t&&!r)?30:31)));
 const ix=b=>31-Math.clz32(b);
 function pair(t,i){
  const a=T[t-1],b=T[t],r=C[t-1],s=C[t],A=a[i],B=a[i+1],D=b[i];let u=0,v=0,w=0;
  for(let U=A;U;U&=U-1)for(let V=B;V;V&=V-1){
   const x=U&-U,y=V&-V,z=Math.abs(r[i]+8*ix(x)-r[i+1]-8*ix(y)),Z=1<<(z>>3);
   if((z&7)===s[i]&&(D&Z)){u|=x;v|=y;w|=Z;}
  }
  if(!w)throw Error("empty pair");
  a[i]=u;a[i+1]=v;b[i]=w;return u!==A||v!==B||w!==D;
 }
 function tri(t,i){
  const a=T[t-2],b=T[t-1],d=T[t],r=C[t-2],s=C[t-1],e=C[t];
  const A=a[i],B=a[i+1],D=a[i+2],X=b[i],Y=b[i+1],Z=d[i];let outA=0,outB=0,outD=0,outX=0,outY=0,outZ=0;
  for(let J=B;J;J&=J-1){
   const j=J&-J,v=r[i+1]+8*ix(j);
   for(let I=A;I;I&=I-1){
    const x=I&-I,h=Math.abs(r[i]+8*ix(x)-v),H=1<<(h>>3);if((h&7)!==s[i]||!(X&H))continue;
    for(let K=D;K;K&=K-1){
     const k=K&-K,l=Math.abs(r[i+2]+8*ix(k)-v),L=1<<(l>>3),u=Math.abs(h-l),U=1<<(u>>3);
     if((l&7)!==s[i+1]||!(Y&L)||(u&7)!==e[i]||!(Z&U))continue;
     outA|=x;outB|=j;outD|=k;outX|=H;outY|=L;outZ|=U;
    }
   }
  }
  if(!outZ)throw Error("empty diamond");
  a[i]=outA;a[i+1]=outB;a[i+2]=outD;b[i]=outX;b[i+1]=outY;d[i]=outZ;
  return outA!==A||outB!==B||outD!==D||outX!==X||outY!==Y||outZ!==Z;
 }
 let cycles=0;
 for(;;){let changes=0;cycles++;
  for(let t=1;t<=depth;t++)for(let i=0;i<T[t].length;i++)changes+=pair(t,i);
  for(let t=2;t<=depth;t++)for(let i=0;i<T[t].length;i++)changes+=tri(t,i);
  for(let t=depth;t>=1;t--)for(let i=T[t].length-1;i>=0;i--)changes+=pair(t,i);
  for(let t=depth;t>=2;t--)for(let i=T[t].length-1;i>=0;i--)changes+=tri(t,i);
  if(!changes)break;
 }
 return {T,cycles};
}
const {c,a,A}=raw(), {T,cycles}=close(c,16),src=T[0];
const low=Uint8Array.from(src,b=>31-Math.clz32(b&-b)),high=Uint8Array.from(src,b=>31-Math.clz32(b));
const q=Int8Array.from(a,(x,i)=>(x>>3)-low[i]),B=Int16Array.from(A,(x,i)=>x-low[i]),need=Uint8Array.from(high,(x,i)=>+(x>A[i]));
if(a.some((x,i)=>!(src[i]&(1<<(x>>3)))||(x>>3)>A[i]))throw Error("source invariant");
const z=lin(need,B,q);
if(z.best!==54||z.counts.join()!==Array.from({length:16},(_,i)=>i+11).join()||cycles!==19)throw Error(JSON.stringify(z));

console.log({best:z.best,counts:z.counts,cycles});
```

The measured interior colors and the common cap are still supplied inputs. No claim derives them from primality or proves the infinite conjecture.
