# A prime wheel tightens the colored Gilbreath source certificate

On the measured 8,192-half-gap panel from prime 3 (cap 36, full mod-8 row colors supplied), the positive-source independent-interval observer drops from **73 to 71 exact source reads** when its depth-16 pass incorporates a prime wheel mod 15. One optimal split is 19 anchors and 52 exact half-gaps; the tied anchor counts are 19 through 40. Mod 3 by itself leaves the old exact frontier unchanged. Mod 105 and 1155 leave the mod-15 read frontier unchanged in the 30-pass replay. This is a direct prime-specific restriction, not an asserted asymptotic law or an optimum for the stronger shared-diamond observer.

| Modulus | Gap-only cost | Gap cost with one anchor | Minimum total | Anchor-only cost |
| --- | ---: | ---: | ---: | ---: |
| 3 | 214 | 102 | 73 | 100 |
| 15 | 211 | 99 | 71 | 99 |
| 105 | 211 | 99 | 71 | 99 |
| 1155 | 211 | 99 | 71 | 99 |

## Prime phase as a source constraint

If the source gap is g_i, a residue state r_i for the left prime must advance by 2g_i modulo the wheel modulus. Starting at the supplied residue 3, construct all states reachable across the independent source domains. Except for the small-prime prefix, accept only states coprime to the wheel. The code conservatively suspends the receiving-state test for the first q transitions, where q is the largest wheel prime: after q transitions the actual odd prime is larger than q even using only the lower bound g_i≥1. Sweep backward and keep only edges reaching a possible suffix. Intersect each source interval with the hull of its retained gap labels. This test uses no measured prime residues after the seed and is sound for every increasing prime sequence with these colors and intervals; no claim of sufficiency for consecutive primes is needed.

Alternate this wheel pass with [the depth-16 two-sided color pass](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md), initiating color-zero sources at 8. The prime wheel is an automaton on cumulative gap sums; its advantage is carrying a common phase across slots that the ordinary independent-interval test treated separately. After propagation, the exact read-budget scanner uses only the surviving interval **endpoints**. Its optimality therefore pertains to that defined relaxation, not to joint wheel-constrained read selection. The finite results are after 30 paired passes, not claims of convergence. The measured interior colors remain inputs, so this does not settle Gilbreath's conjecture.

## JavaScript replay

The color pass and hard-budget scanner are as in the [replayed positive-source frontier](https://github.com/eliottcassidy2000/math/blob/b41f61235309cc4ee01c33765787034bed60ad6e/research/gilbreath-two-sided-74-read-hard-anchor-frontier.md). Here the module `primeSweep` adds the arithmetic constraint.

```js
function primeSweep(L,U,ms){
const N=L.length,M=ms.reduce((a,b)=>a*b,1),ok=new Uint8Array(M);
for(let p=0;p<M;p++)ok[p]=+ms.every(m=>p%m);
const X=ms.at(-1),V=new Uint8Array((N+1)*M);V[3%M]=1;
for(let i=0;i<N;i++)for(let r=0;r<M;r++)if(V[i*M+r]){
 for(let g=L[i];g<=U[i];g+=8){const q=(r+2*g)%M;if(i<X||ok[q])V[(i+1)*M+q]=1;}
}
let changes=0;
for(let i=N-1;i>=0;i--){
 let lo=100,hi=-1;
 for(let r=0;r<M;r++)if(V[i*M+r]){
  let yes=false;
  for(let g=L[i];g<=U[i];g+=8){const q=(r+2*g)%M;if((i<X||ok[q])&&V[(i+1)*M+q]){lo=Math.min(lo,g);hi=Math.max(hi,g);yes=true;}}
  if(!yes)V[i*M+r]=0;
 }
 if(hi<0)throw Error("infeasible prime support");
 if(lo!==L[i]||hi!==U[i]){L[i]=lo;U[i]=hi;changes++;}
}
return changes;
}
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
function tighten(C,depth,passes,ms){
 const U=C.slice(0,depth+1).map(row=>Int16Array.from(row,c=>36-((36-c)&7))),
       L=C.slice(0,depth+1).map(row=>Int16Array.from(row));
 for(let i=0;i<C[0].length;i++) if(!L[0][i])L[0][i]=8;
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
 for(let k=0;k<passes;k++){let n=primeSweep(L[0],U[0],ms);for(let t=1;t<=depth;t++)n+=sweep(t);for(let t=depth;t>=1;t--)n+=sweep(t);changes.push(n);if(!n)break;}
 return {U,L,changes};
}
function mixed(a,A,L,U,variant=false){
const q=Int8Array.from(a,(x,i)=>(x-L[i])/8),B=Int16Array.from(a,(x,i)=>A[i]-(L[i]>>3));
const req=Uint8Array.from(a,(x,i)=>Number((U[i]>>3)>A[i]));
const n=req.lastIndexOf(1)+1,M=variant?a.length:n;
const dp=new Int16Array(M+1).fill(30000),back=new Int32Array(M+1);dp[0]=0;
let answer=30000,end=-1;
const cumulative=new Int16Array(M+1);for(let i=M-1;i>=0;i--)cumulative[i]=cumulative[i+1]+req[i];
for(let i=0;i<=M;i++){
 if(dp[i]+cumulative[i]<answer){answer=dp[i]+cumulative[i];end=i;}
 if(i===M)break;
 const cnt=new Int32Array(5),forced=new Int32Array(4),sum=new Int32Array(4),left=new Int32Array(20);
 let total=0,all=0;
 for(let j=i;j<M;j++){
  const x=q[j],b=B[j],need=req[j];total+=x;cnt[x]++;all+=need;
  for(let h=0;h<4;h++){
   if(need&&b<h){forced[h]++;sum[h]+=x;left[5*h+x]++;}
  }
  let best=all;
  for(let h=0;h<4;h++){
   let load=total-sum[h]-h,reads=forced[h];
   for(let x=4;x&&load>0;x--){
    const take=Math.min(cnt[x]-left[5*h+x],Math.ceil(load/x));load-=take*x;reads+=take;
   }
   if(load<=0&&reads<best)best=reads;
  }
  if(dp[i]+best+1<dp[j+1]){dp[j+1]=dp[i]+best+1;back[j+1]=i;}
 }
}
let cuts=[end];while(cuts[0]>0)cuts.unshift(back[cuts[0]]);
return {answer,end,anchors:cuts.length-1,gaps:answer-(cuts.length-1),n,last:cuts.slice(-10)};
}
function frontier(a,A,L0,U0,Pmax=223){const q=a.map((x,i)=>(x-L0[i])/8),need=a.map((x,i)=>+((U0[i]>>3)>A[i])),allowed=Int16Array.from(A,(b,i)=>b-(L0[i]>>3));
const M=need.lastIndexOf(1)+1, P=[0], L=Pmax, U=20000;
for(let i=0;i<M;i++)P.push(P[i]+need[i]);
const mk=()=>new Int16Array(L).fill(U);
const models=[0,1,2,3,4].map(t=>{
 const C=[1,2,3,4].map(x=>t===4?0:Math.floor(t/x)), stride=[1];
 for(let i=0;i<4;i++)stride.push(stride[i]*(C[i]+1));
 const states=Array.from({length:stride[4]},(_,s)=>C.map((x,i)=>Math.floor(s/stride[i])%(x+1)));
 const next=states.map((v,s)=>v.map((a,j)=>a<C[j]?s+stride[j]:s));
 const reward=states.map(v=>{let b=t,c=0;for(let j=0;j<4;j++){const take=Math.min(v[j],Math.floor(b/(j+1)));c+=take;b-=take*(j+1);}return c;});
 return {t,next,reward,prev:states.map(mk), out:states.map(mk)};
});
let ready=mk(), done=mk(),best=mk();ready[0]=0;best[0]=P[M];
for(let i=0;i<M;i++){
 done.fill(U);
 for(let m of models){
  const {t,next,reward,prev,out}=m;
  for(let k=0;k<L;k++)prev[0][k]=Math.min(prev[0][k],ready[k]);
  const force=need[i]&&allowed[i]<t,c=t===4?need[i]:+(q[i]>0||force);
  for(const a of out)a.fill(U);
  for(let s=0;s<prev.length;s++){
   const j=!force&&q[i]>0?next[s][q[i]-1]:s, a=prev[s],b=out[j];
   for(let k=0;k<L;k++)if(a[k]+c<b[k])b[k]=a[k]+c;
  }
  for(let s=0;s<out.length;s++)for(let k=0;k+1<L;k++)if(out[s][k]-reward[s]<done[k+1])done[k+1]=out[s][k]-reward[s];
  m.prev=out;m.out=prev;
 }
 for(let k=0;k<L;k++)best[k]=Math.min(best[k],done[k]+P[M]-P[i+1]);
 [ready,done]=[done,ready];
}
const pareto=[];let low=U;
for(let k=0;k<L;k++)if(best[k]<low){low=best[k];pareto.push([k,low]);}
const lower=[];
const cross=([x,y],[a,b],[c,d])=>(a-x)*(d-y)-(b-y)*(c-x);
for(let v of pareto){while(lower.length>=2&&cross(lower.at(-2),lower.at(-1),v)<0)lower.pop(); lower.push(v);}
const N=pareto.filter(v=>!lower.includes(v));

return {pareto,unsupported:N,total:Math.min(...pareto.map(([k,g])=>k+g)),ties:pareto.filter(([k,g])=>k+g===Math.min(...pareto.map(([j,h])=>j+h)))};}
const {c,a,A}=raw();
const summary=[[3],[3,5],[3,5,7],[3,5,7,11]].map(ms=>{
 const {L,U}=tighten(c,16,30,ms);
 if(a.some((x,i)=>x<L[0][i]||x>U[0][i]||(x>>3)>A[i]))throw Error("bad interval");
 const z=frontier(a,A,L[0],U[0]);
 return [z.total,z.ties[0][0],z.ties.at(-1)[0],z.pareto[0][1],z.pareto[1][1],z.pareto.at(-1)[0],z.unsupported.length];
});
if(summary.map(x=>x.join()).join(";")!=="73,21,43,214,102,100,13;71,19,40,211,99,99,12;71,19,40,211,99,99,12;71,19,40,211,99,99,12")throw Error(JSON.stringify(summary));
console.log(summary);
```
