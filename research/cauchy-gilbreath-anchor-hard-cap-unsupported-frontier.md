# Hard anchor caps expose 16 Gilbreath tradeoffs missed by pricing

[Euler's supporting-price frontier](https://github.com/eliottcassidy2000/math/blob/d817f8c84e0704d609811b4aa71a981a10785433/research/euler-gilbreath-hybrid-anchor-price-frontier.md) gives the vertices of the lower hull for the valid **uncontracted** directed observer. A hard anchor budget is different: a Pareto-optimal plan need not win at any positive linear price ratio. There are exactly **137** nondominated (anchor, gap) pairs in this model. Of these, **121** are supported (including collinear ties), and the remaining **16** are unsupported:

```
( 2,181) ( 4,174) ( 6,167) ( 8,160)
(10,154) (12,148) (14,143) (16,138)
(26,118) (28,115) (30,112) (32,109)
(34,106) (36,103) (38,100) (40, 97)
```

For example, with at most two additional anchors the exact minimum is **181 gap reads**. Pricing at any ratio cannot return it: the neighboring plans (1,182) and (3,175) beat it on opposite sides of their price tie. The pure endpoints are (0,222) and (160,0); beyond 160 anchors a plan is dominated. The observation regime is still offline with measured mod-8 colors, the common half-gap cap and initial prime 3 supplied.

## Resource-indexed replay of the 26 states

Use [Gauss's 26-state block scanner](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md). Instead of minimizing a weighted sum or keeping only globally tied splits, give each open state a vector indexed by the exact number of already paid anchors. Each entry is the minimum gap-read cost. A close adds one anchor by shifting the vector and subtracts the local gap refund. Starting a block inherits the completed-prefix vector. The unanchored suffix charges its restrictive sites without changing the index. Future costs depend only on the histogram state and the anchor count, so this remains exact; there is no relaxation to a convex frontier.

The scan costs O(26 n K) elementary operations for anchor cap K=160 after the gate allowances are supplied. Delete dominated pairs in increasing anchor order and build the lower hull with integer cross products, keeping collinear pairs. A nondominated point not on that hull is precisely a hard-cap optimum that no positive price ratio selects. This scan uses the uncontracted replay only and is not affected by the withdrawn two-row shortcut.

~~~js
const K=8192,p=[],sieve=new Uint8Array(90000);
for(let n=2;p.length<K+2;n++)if(!sieve[n]){
 p.push(n);for(let j=n*n;j<sieve.length;j+=n)sieve[j]=1;
}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const H=Math.max(...a), ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){
 const row=new Uint8Array(K-t);
 for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}
 rows.push(row);
}
const inf=30000,A=new Int16Array(K).fill(inf),hist=[0,0,0,0,0];
for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));
 let prev=inf;
 for(let i=0;i<r.length;i++){
  const b=A[i], l=s[i],u=s[i+1],c=r[i];
  A[i]=Math.min(prev,((l-u)&7)===c?b+(c+u-l)/8:inf);
  prev=((u-l)&7)===c?b+(c+l-u)/8:inf;
 }
 A[r.length]=prev;
}
for(let i=0;i<K;i++){
 if(Math.floor(a[i]/8)>A[i])throw Error("exact source fails");
 if(Math.floor((H-(a[i]&7))/8)>A[i])hist[A[i]]++;
}
if(p.at(-1)!==84053||H!==36||hist.join()!=="35,117,55,15,0")
 throw Error("wrong directed observer census");
const base=a.map(x=>(x&7)||8), q=a.map((x,i)=>(x-base[i])/8);
const need=a.map((x,i)=>+(Math.floor((H-(x&7))/8)>A[i]));
const allowed=Int16Array.from(A,(b,i)=>b-(base[i]===8?1:0));
const M=need.lastIndexOf(1)+1, P=[0], L=161, U=20000;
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
if(pareto.length!==137||lower.length!==121||N.map(v=>v.join()).join(";")!=="2,181;4,174;6,167;8,160;10,154;12,148;14,143;16,138;26,118;28,115;30,112;32,109;34,106;36,103;38,100;40,97")throw Error("frontier");
~~~
