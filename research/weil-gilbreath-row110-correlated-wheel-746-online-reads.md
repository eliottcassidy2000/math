# The 47-wheel seed in 746 exact queries: retain paths for six folds

The [product-projection certificate](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md) needs 2,497 exact magnitude queries. On the same 262,144 prime half-gaps with the same observations (coarse bands, parity, the first prime 3, and divisibility tests through 47), keeping wheel paths through six difference folds takes **746** queries. A fresh full-board replay without query access confirms identical row 110, lane caps (2,1), safe leading wall and binary row 112. No intermediate or final prime position is furnished.

| Exact wheel-path horizon | Exact magnitude queries |
| ---: | ---: |
| 0 (product projection) | 2,497 |
| 2 | 1,619 |
| 4 | 1,078 |
| 6 | 746 |

Keep the full reachable-and-co-reachable wheel state sets from the unqueried tape. An iterated absolute difference of depth t ≤ 6 at output i admits a cone on [i,i+t]. Enumerate its compatible wheel paths from every viable state in layer i, requiring each successor to be viable. Each successor respects the named raw band and a cumulative-upper-count increment of zero or one. Before exact queries this is the exact cone image of the global wheel model: viability gives a prefix to the start and a suffix from the end. After querying starts, filter each edge inside the cone by the current raw interval or singleton. Queries outside the cone are not enforced in this computation, so it remains sound and shrinking a queried site can change only its usual dependency cone. Adjacent gaps can each be ambiguous without admitting all four pair choices.

For later rows use the earlier shared-middle interval transfer. Selection sees only bands, viable state sets and previous replies. The check builds enclosures afresh from the coarse tape and final bounds and cannot query. This is not a proof of renewal. The [same-span obstruction](https://github.com/eliottcassidy2000/math/blob/1113490a12a820967831387a987139f1cbcaaf37/research/littlewood-gilbreath-row110-coarse-endpoint-wheel-four-obstructions.md) shows that the 47-wheel by itself can allow the wrong seed even when the endpoint is supplied.

## Replay (JavaScript)
```js
function online(A,B,read,D=110,local=null,H0=0){
const N=A.length,lo=[Uint8Array.from(A)],hi=[Uint8Array.from(B)];
const dist=(l,h,s)=>{if(l>0)return l;if(h<0)return -h;const r=(-l)&(s-1);return Math.min(r,s-r)};
const near=(l,h,v)=>v<l?l-v:v>h?v-h:(v-l)&1;
const top=(f,x,X,z,Z)=>Math.max(Math.max(f-x,X-f)-near(z,Z,f),Math.max(f-z,Z-f)-near(x,X,f));
function update(t,i){
 if(t<=H0)return local(i,t,lo[0],hi[0]);
 const a=lo[t-1],b=hi[t-1],x=a[i],y=a[i+1],X=b[i],Y=b[i+1];
 let L=Math.max((x^y)&1,x-Y,y-X),H=Math.max(X-y,Y-x);
 if(t>=2&&L<H){
  const a=lo[t-2],b=hi[t-2],x=a[i],y=a[i+1],z=a[i+2],X=b[i],Y=b[i+1],Z=b[i+2];
  H=Math.min(H,Math.max(top(y,x,X,z,Z),top(Y,x,X,z,Z)));
  L=Math.max(L,Math.min(dist(x-Z,X-z,2),dist(x+z-2*Y,X+Z-2*y,(x===X&&z===Z)?4:2)));
 }
 return L|(H<<8);
}
for(let d=1;d<=D;d++){const l=new Uint8Array(N-d),h=new Uint8Array(N-d);for(let i=0;i<N-d;i++){const v=update(d,i);l[i]=v&255;h[i]=v>>8;}lo.push(l);hi.push(h);}
let count=0,updated=0;
function refine(j){
 const x=read(j);if((x!==lo[0][j]&&x!==hi[0][j])||lo[0][j]===hi[0][j])throw Error(["bad",j]);
 lo[0][j]=hi[0][j]=x;count++;
 let f0=j,e0=j,f1=j+1,e1=j;
 for(let d=1;d<=D;d++){
   let l=Math.max(0,Math.min(e0>=f0?f0-1:N,e1>=f1?f1-2:N)),r=Math.min(N-d-1,Math.max(e0,e1));
   let s=N,e=-1;
   for(let i=l;i<=r;i++){
    updated++;const v=update(d,i),L=v&255,H=v>>8;
    if(L!==lo[d][i]||H!==hi[d][i]){s=Math.min(s,i);e=i;lo[d][i]=L;hi[d][i]=H;}
   }
   if(e<0&&e0<f0)break;f1=f0;e1=e0;f0=s;e0=e;
 }
}
function pick(d,i){
 let k=i;
 for(let t=d;t>0;t--){
  const a=lo[t-1],b=hi[t-1],x=b[k]>a[k],y=b[k+1]>a[k+1];
  if(y&&(!x||b[k+1]-a[k]>=b[k]-a[k+1]))k++;
 }
 if(lo[0][k]!==hi[0][k])return k;
 for(let j=i;j<=i+d;j++)if(lo[0][j]!==hi[0][j])return j;
 throw Error(["unresolved",d,i]);
}
for(let d=0;d<D;d++)while(hi[d][0]>1)refine(pick(d,0));
for(let i=0;i<N-D;i++)while(hi[D][i]!==lo[D][i])refine(pick(D,i));
return {count,updated,A:lo[0],B:hi[0],seed:lo[D]};
}
function independent(A,B,cap=110){
 const out=online(A,B,()=>{throw Error('unexpected query');},cap),s=out.seed;
 let c=[0,0];for(let j=0;j<s.length;j++)c[j&1]=Math.max(c[j&1],s[j]);
 let full;for(let d=cap;d<=128;d++){if(s[0]>1)throw Error('wall');if(full===undefined&&s.subarray(0,A.length-d).every(x=>x<=1))full=d;for(let j=0;j<A.length-d-1;j++)s[j]=Math.abs(s[j]-s[j+1]);}
 return {c,full};
}
function sparse(lo,hi,allowed,first=3,last=null){
 const n=lo.length,L=[Int32Array.of(0)];let base=first,most=1,visits=1;
 for(let t=0;t<n;t++){
   base+=2*lo[t];const u=hi[t]!==lo[t],old=L[t],cand=[];
   for(let r of old){
      if(cand.at(-1)!==r&&allowed[base+4*r])cand.push(r);
      if(u&&allowed[base+4*(r+1)])cand.push(r+1);
   }
   L.push(Int32Array.from(cand));most=Math.max(most,cand.length);visits+=cand.length;
   if(cand.length===0||visits>12000000)throw Error(['frontier',t,cand.length,visits]);
 }
 let back=new Array(n+1),bnd=[];let live=new Set(last===null?L[n]:[(last-base)/4]),force=0,ambiguity=0,pairs=0;
 back[n]=Int32Array.from(live);if(live.size===1)bnd.push(n);if(live.size===1&&!L[n].includes([...live][0]))throw Error('endpoint unreach');
 for(let t=n-1;t>=0;t--){
   const next=new Set, u=hi[t]>lo[t];let a=false,b=false;
   for(const k of L[t]){if(live.has(k)){a=true;next.add(k);}if(u&&live.has(k+1)){b=true;next.add(k);}}
   if(u&&(!a||!b)){force++;if(a)hi[t]=lo[t];else if(b)lo[t]=hi[t];else throw Error('no transition');}
   if(a&&b)ambiguity++;
   live=next;back[t]=Int32Array.from(live);if(live.size===1)bnd.push(t);
 }
 return {force,ambiguity,most,visits,lastStates:L[n].length,bnd:bnd.reverse(),back};
}
function getLocal(back,origLo,H0){
 const v=new Uint8Array(H0+1),u=new Uint8Array(H0+1);
 let p0,d,a,b,l,h;
 function explore(t,k){
  if(t>d){u.set(v);for(let x=d;x>0;x--)for(let j=0;j<x;j++)u[j]=Math.abs(u[j]-u[j+1]);l=Math.min(l,u[0]);h=Math.max(h,u[0]);return;}
  const i=p0+t,m=origLo[i];
  if(a[i]===m&&back[i+1].includes(k)){v[t]=m;explore(t+1,k);}
  if(b[i]===m+2&&back[i+1].includes(k+1)){v[t]=m+2;explore(t+1,k+1);}
 }
 return (i,t,A,B)=>{
  p0=i;d=t;a=A;b=B;l=255;h=-1;for(const k of back[i])explore(0,k);
  if(h<0)throw Error(['empty local',i,t]);return l|(h<<8);
 }
}
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}

const {raw,lo,hi}=fixture();
const M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47])for(let i=2*p;i<M.length;i+=p)M[i]=0;
const orig=lo.slice(),{back}=sparse(lo,hi,M),local=getLocal(back,orig,6);
const w=online(lo,hi,i=>raw[i],110,local,6);
const {seed}=online(w.A,w.B,()=>{throw Error("certificate requests another read")},110,local,6);
const caps=[0,0];for(let i=0;i<seed.length;i++)caps[i&1]=Math.max(caps[i&1],seed[i]);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const r111=fold(seed),r112=fold(r111);
if(w.count!==746||caps.join()!=="2,1"||r111[0]>1||r112.some(z=>z>1))throw Error("replay");
console.log({queries:w.count,caps,binary112:true});
```
