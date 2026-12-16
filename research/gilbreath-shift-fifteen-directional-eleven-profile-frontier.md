# The raw one-missing directional frontier across all minimal two-flag profiles

The [pinned raw-direction result](https://github.com/eliottcassidy2000/math/blob/1880b5e70f0a83d2801527c1315b099e60a689f8/research/gilbreath-shift-fifteen-raw-directional-flag-frontier.md) prices three individual banks. Optimizing within **all eleven profiles** of the [symmetric two-flag frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) gives the same minima at 561 and 562. The optimal 562 profile is unique in this pool **for every direction split**, for either fixed or adaptive reads. Direction only changes the adaptive cost at 561:

| Reserve | two hidden losses | one each | two false alarms | fixed (all splits) |
|---:|---:|---:|---:|---:|
|561|12|10|8|13|
|562|6|6|6|7|

This is not a global storage frontier for banks deliberately designed for directional rather than arbitrary false flags; only the established eleven profiles enter the comparison. Each profile contributes its *raw* dangerous words, keeping a positive flag as a true loss. We reuse the pairwise fixed-read test and the separate directional lie counters. In the symmetric-profile pool no new geometry overtakes the per-direction winners, including the cases whose symmetric worst-case depths differ.

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);

const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));
const N=W.length,pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const T=new Map();
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++)for(let l=0;l<N;l++){
 const I=(1<<i)|(1<<j)|(1<<k)|(1<<l), b=pop(W[i][1][0]|W[j][1][1]|W[k][1][2]|W[l][1][3]);
 T.set(I,Math.min(T.get(I)??29,b));
}
const T0=[...T].filter(([I,b])=>![...T].some(([J,c])=>J!==I&&(J&I)===J&&c<=b));



const tuples=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++)for(let l=0;l<N;l++){
 const js=[i,j,k,l],I=(1<<i)|(1<<j)|(1<<k)|(1<<l),bs=js.map((j,k)=>W[j][1][k]),u=bs.reduce((a,b)=>a|b,0),b=pop(u);
 const A=js.map((j,k)=>1<<k),idx=[...new Set(js)],parts=idx.map(j=>js.reduce((m,v,k)=>m|((v===j)?1<<k:0),0)); 
 const counts=Array(16).fill(0); let avail=0;for(let h=0;h<P.length;h++)if(u>>h&1){let p=0;for(let q=0;q<4;q++)if(bs[q]>>h&1)p|=1<<q;avail|=1<<p;counts[p]++;}
 const single=bs.map(pop); tuples.push({idx,parts,b,avail,js,single,counts});
}
const lmem=new Map();
function spared(B){if(lmem.has(B))return lmem.get(B);const a=Array(16).fill(-99);a[0]=0;
 for(let p=1;p<16;p++)if(B>>p&1)for(let q=0;q<16;q++)if(!(q&p))a[q|p]=Math.max(a[q|p],a[q]+1);
 const v=Math.max(...a);lmem.set(B,v);return v;}

const cache2=new Map(), strides=[1,3,9,27], jumps=Array.from({length:16},(_,p)=>strides.reduce((t,v,i)=>t+((p>>i&1)?v:0),0));
const accept=Array.from({length:16},(_,p)=>Array.from({length:81},(_,k)=>k).filter(k=>strides.every((v,i)=>!(p>>i&1)||Math.floor(k/v)%3<2)).reverse());
function spare2(A){
 let key=0;for(let p=1;p<16;p++)key=3*key+Math.min(2,A[p]);if(cache2.has(key))return cache2.get(key);
 const dp=Array(81).fill(-99);dp[0]=0;let ans=0;
 for(let p=1;p<16;p++)for(let c=0;c<Math.min(2,A[p]);c++)for(const k of accept[p]){const j=k+jumps[p];dp[j]=Math.max(dp[j],dp[k]+1);ans=Math.max(ans,dp[j]);}
 cache2.set(key,ans);return ans;
}
function noise(a,r){
 for(const {idx,parts,b,avail,js,single,counts} of tuples){
   if(!js.every((j,k)=>a[j]+single[k]<=r))continue;
   let h=b,m=avail;for(let i=0;i<idx.length;i++)if(a[idx[i]]){h+=a[idx[i]];m|=1<<parts[i];}
   if(h<=r+2||h-spared(m)<=r)return false;
   if(r>=2&&h<=r+6){const A=counts.slice();for(let i=0;i<idx.length;i++)A[parts[i]]+=a[idx[i]];if(h-spare2(A)<=r-2)return false;}
 }
 return true;
}
function optimize(r){
 const L= W.map(([x,a],i)=>[x,Math.max(0,r+1-T.get(1<<i)),Math.max(0,r+1-Math.min(...a.map(pop)))]);
 const sites=new Map(L.map(([x],i)=>[x,i]));
 const needs=X.map((x,i)=>sites.has(x)?0:Math.max(0,r+1-d[i])),base=needs.reduce((a,b)=>a+b,0),a=[];
 const Pairs=Q.map(p=>[p,X.flatMap((x,i)=>X.includes(x+p)&&legal(p,x)?[[i,X.indexOf(x+p)]]:[])]).sort((a,b)=>a[1].length-b[1].length);
 let best=Infinity,result=null,baseFloor=Infinity,states=0, ALL=[];
 function save(need){
  const A=Pairs.map(([p,L])=>[p,L.filter(([i,j])=>need[i]&&need[j])]).sort((a,b)=>a[1].length-b[1].length);
  let b=[];
  function go(j,L){
   if(L.length+A.length-j<=b.length)return;
   if(j===A.length){b=L.slice();return;}
   const [p,L0]=A[j];for(const [i,k] of L0)if(need[i]&&need[k]){need[i]--;need[k]--;L.push([p,i,k]);go(j+1,L);L.pop();need[i]++;need[k]++;if(b.length===A.length)return;}go(j+1,L);
  }
  go(0,[]);return b;
 }
 function visit(j,n){
  if(n+base-Q.length>562)return;
  if(j<N){for(let v=L[j][1];v<=L[j][2];v++){a.push(v);visit(j+1,n+v);a.pop();}return;}
  if(!noise(a,r))return;
  if(T0.some(([I,b])=>b+a.reduce((s,v,k)=>s+((I>>k&1)?v:0),0)<r+1))return;
  states++;
  const need=needs.slice(); for(const [k,i] of sites)need[X.indexOf(k)]=a[i];
  const pairs=save(need),cost=base+n-pairs.length;
  if(cost<=562){const row={a:a.slice(),base,total:base+n,cost,pairs:pairs.map(([p,i,j])=>[p,X[i],X[j]])};if(cost<best){best=cost;result=row;}ALL.push(row);}
 }
 visit(0,0);
 const left=needs.slice();for(const [x,i] of sites)left[X.indexOf(x)]=result.a[i];
 const bank=result.pairs.map(([p,x,y])=>{left[X.indexOf(x)]--;left[X.indexOf(y)]--;return [p,x];});
 for(const p of Q.filter(p=>!bank.some(([q])=>q===p))){
   const i=X.findIndex((x,i)=>left[i]&&legal(p,x));if(i<0)throw Error('missing singleton');
   left[i]--;bank.push([p,X[i]]);
 }
 let p=170;
 for(const [i,x] of X.entries())for(let j=0;j<left[i];j++){while(!prime(++p)){} bank.push([p,x]);}

 const AA=X.map(x=>bank.filter(([p,y])=>(x-y)%p===0).length);
 if(new Set(bank.map(([p])=>p)).size!==bank.length || bank.some(([p,y])=>p<=109||!prime(p)||!legal(p,y)))throw Error('illegal bank');
 if(bank.some(([p,y])=>W.filter(([x])=>(x-y)%p===0).length>1))throw Error('variable double');
 if(X.some((x,i)=>!sites.has(x)&&AA[i]+d[i]<=r))throw Error('fixed site failed');
 for(const [I,b] of T)if(b+W.reduce((s,[x],k)=>s+((I>>k&1)?AA[X.indexOf(x)]:0),0)<=r)throw Error('family can be killed');
 if(!noise(W.map(([x])=>AA[X.indexOf(x)]),r))throw Error('false-report collision');
 if(bank.length!==best)throw Error('budget');
 return {r,best,result,cap:p,states,ALL};
}



function readGrouped(V,a,r,t,omit=[]){
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[x,[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)]]).filter(([x,S])=>S.length<=r));
 if(supp.flat().some(([x,S])=>S.length!==r))throw Error('unsupported smaller');
 const worlds=[...new Map(supp.flat().map(([x,S])=>[S.join(),S])).values()];
 const fail=worlds.map(S=>supp.reduce((b,ss,i)=>b|(ss.some(([x,T])=>T.join()===S.join())?1<<i:0),0));
 const labels=[...new Set(worlds.flat())],all=(1<<worlds.length)-1,G=new Map();
 for(const q of labels){if(omit.includes(q))continue;const mask=worlds.reduce((m,S,i)=>m|(S.includes(q)?1<<i:0),0);if(mask===all||mask===0)continue;if(!G.has(mask))G.set(mask,[]);G.get(mask).push(q);}
 const g=[...G].sort((a,b)=>b[1].length-a[1].length),M=g.map(([mask])=>mask),A=g.map(([m,L])=>L.length);
 const step=[];let S=1;for(const a of A){step.push(S);S*=a+1;}
 const dead=Array(1<<worlds.length).fill(false);
 for(let n=1;n<dead.length;n++){let f=0;for(let i=0;i<worlds.length;i++)if(n>>i&1)f|=fail[i];dead[n]=f===15;}
 const cols=(R)=> M.map((m,i)=>[m,i]).filter(([m,i])=>Math.floor(R/step[i])%(A[i]+1));
 const cache=new Map();
 function adapt(V,R,d){
  const B=V.reduce((a,b)=>a|b,0);if(!dead[B])return true;
  if(!d)return false;
  const key=V.join()+"/"+R+"/"+d;if(cache.has(key))return cache.get(key);
  for(const [m,i] of cols(R)){
   const X=V.map((a,i)=>(a&m)|((V[i-1]??0)&~m)),Y=V.map((a,i)=>(a&~m)|((V[i-1]??0)&m));
   if(adapt(X,R-step[i],d-1)&&adapt(Y,R-step[i],d-1)){cache.set(key,true);return true;}
  }
  cache.set(key,false);return false;
 }
 let depth=0;while(depth<=labels.length&&!adapt([all,...Array(t).fill(0)],S-1,depth))depth++;
 function check(M){
  const H=new Map();
  for(let i=0;i<worlds.length;i++){
    const q=M.reduce((a,m,j)=>a|((m>>i&1)<<j),0);
    function go(j,d,x){const f=(H.get(x)??0)|fail[i];if(f===15)return false;H.set(x,f);if(!d)return true;for(let k=j;k<M.length;k++)if(!go(k+1,d-1,x^1<<k))return false;return true;}
    if(!go(0,t,q))return false;
  }
  return true;
 }
 const pick=[];
 function fixed(i,d){
  if(i===A.length)return d===0&&check(pick.flatMap((v,j)=>Array(v).fill(M[j])))?pick.slice():null;
  for(let v=0;v<=Math.min(d,A[i]);v++){pick.push(v);const z=fixed(i+1,d-v);pick.pop();if(z)return z;}return null;
 }
 if(depth>labels.length)return {impossible:true,groups:g.map(([m,L])=>L)};
 let fi=depth,VV=null;while(fi<=labels.length&&!(VV=fixed(0,fi)))fi++;
 const allFixed=[];function allF(i,d){if(i===A.length){if(d===0&&check(pick.flatMap((v,j)=>Array(v).fill(M[j]))))allFixed.push(pick.slice());return;}for(let v=0;v<=Math.min(d,A[i]);v++){pick.push(v);allF(i+1,d-v);pick.pop();}}allF(0,fi);
 return {a,depth,fi,groups:g.map(([m,L])=>L),sel:VV,allFixed,worlds,fail,states:cache.size};
}


function fixed(W,F,f,g,e){
 const Q=[...new Set(W.flat())],m=1<<W.length,pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
 const T=[];
 for(let s=1;s<m;s++){let a=0;for(let i=0;i<W.length;i++)if(s>>i&1)a|=F[i];if(a===15&&!T.some(z=>(s&z)===z))T.push(s)}
 if(T.some(z=>pop(z)!==2))throw Error('not pairwise');
 const P=T.map(z=>W.filter((_,i)=>z>>i&1).map(L=>Q.reduce((a,x,i)=>a|(+L.includes(x)<<i),0)));
 let best=Infinity,S=null;
 for(let z=0;z<1<<Q.length;z++){
  if(pop(z)>=best)continue;
  if(P.every(([a,b])=>Math.max(0,pop(z&a&~b)-f-g)+Math.max(0,pop(z&b&~a)-f-g)>e)){
   best=pop(z);S=Q.filter((_,i)=>z>>i&1);}
 }
 return [isFinite(best)?best:null,S];
}
function adaptive(W,F,f,g,e){
 const all=(1<<W.length)-1,D=new Uint8Array(all+1);
 for(let k=1;k<=all;k++)D[k]=D[k&(k-1)]|F[31-Math.clz32(k&-k)];
 const G=new Map();
 for(const q of new Set(W.flat())){const m=W.reduce((a,S,i)=>a+(S.includes(q)?1<<i:0),0);if(m&&m!==all)G.set(m,(G.get(m)??0)+1);}
 const M=[...G.keys()],A=[...G.values()],R=[];let z=1;
 for(let a of A){R.push(z);z*=a+1;}
 const memo=new Map(),len=(f+1)*(g+1),K=A.reduce((a,b)=>a+b,0);
 function go(b,r,d,e){
  if(D[b.reduce((a,v)=>a|v,0)]!==15)return true;if(!d)return false;
  const k=b.join()+"/"+r+"/"+d+"/"+e;if(memo.has(k))return memo.get(k);
  for(let i=0;i<M.length;i++)if(Math.floor(r/R[i])%(A[i]+1)){
   let m=M[i],n=r-R[i],x=[],y=[];
   for(let a=0;a<=f;a++)for(let c=0;c<=g;c++){let j=a*(g+1)+c;
    x[j]=(b[j]&~m)|(c?b[j-1]&m:0);
    y[j]=(b[j]&m)|(a?b[j-g-1]&~m:0);
   }
   if((!e||go(b,n,d-1,e-1))&&go(x,n,d-1,e)&&go(y,n,d-1,e)){
    memo.set(k,true);return true;
   }
  }
  memo.set(k,false);return false;
 }
 for(let j=0;j<=K;j++)if(go([all,...Array(len-1).fill(0)],z-1,j,e))return j;
 return null;
}

const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
const profiles=optimize(4).ALL;
const values=profiles.map(({a,cost})=>{
 const s=readGrouped(V,a,4,2),line=[0,1,2].map(f=>[adaptive(s.worlds,s.fail,f,2-f,1),fixed(s.worlds,s.fail,f,2-f,1)[0]]);
 return [cost,line];
});
const minima=n=>[0,1,2].map(i=>[0,1].map(j=>Math.min(...values.filter(([b])=>b===n).map(([,x])=>x[i][j]))));
if(JSON.stringify(minima(561))!=='[[12,13],[10,13],[8,13]]'||JSON.stringify(minima(562))!=='[[6,7],[6,7],[6,7]]')throw Error('frontier');
for(let i=0;i<values.length;i++)if(values[i][0]===562&&i!==7&&values[i][1].some(([a,b])=>a<=6||b<=7))throw Error('nonunique profile');
```
