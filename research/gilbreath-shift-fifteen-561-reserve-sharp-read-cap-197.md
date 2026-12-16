# The sharp queried-prime cap at the 561-reserve, nine-read optimum is 197

The [joint two-false-flag frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) gives depth nine with 561 reserve primes. Its least possible largest queried prime is **197**. The previously priced 562-prime bank lowers both depth and cap, to six and 181.

Only the second 561 profile reaches depth nine. Follow the frontier's exact profile exclusion; its sole winning profile has three reserve labels at 64 and three at 70. Each is necessarily a singleton with prime greater than 170: the ten labels below 170 must already be used as double hits, and their available edges do not touch either of these two sites. The remaining dangerous bits form five original-prime bits and five reserve bits. For the lower bound offer **all ten of those bits for free in cap**, even if the selected bank cannot really place all five reserves before the cap. Supplement them with any five of the six guard bits at 64 and 70. None of those menus wins in nine reads, by the exact two-lie decision recursion. Thus six prime labels above 170 are indispensable before reaching depth nine, forcing cap 197.

For the upper bound the menu of all five original bits and the six guards at 64 and 70 already wins in nine. These guards can be assigned to 173, 179, 181, 191, 193, 197. Keep the ten legal double hits of a 561-prime construction and place all remaining singleton guards later. This still uses precisely the first 561 odd primes after 109, so the storage cap stays 4297. The replay checks the physical assignments and the decision lower bound even with all five remaining dangerous reserves made readable. It concerns a divisor certificate, not ten-prime occurrence.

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


const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);const p=optimize(4).ALL.filter(z=>z.cost===561)[1], R=readGrouped(V,p.a,4,2);
const L=R.groups.flat();function adap(omit){
 const C=R.groups.map(G=>G.filter(x=>!omit.includes(x))), M=C.map(G=>R.worlds.reduce((s,y,i)=>s|(y.includes(G[0])?1<<i:0),0));
 const B=R.fail,all=(1<<B.length)-1, step=[],A=C.map(g=>g.length);let S=1;for(const v of A){step.push(S);S*=v+1;}
 const dead=m=>B.reduce((n,a,i)=>n|(m>>i&1?a:0),0)===15,mem=new Map;
 function rec(B,s,h){if(!dead(B.reduce((a,b)=>a|b,0)))return true;if(!h)return false;
 const K=[...B,s,h].join();if(mem.has(K))return mem.get(K);
 for(let i=0;i<A.length;i++)if(Math.floor(s/step[i])%(A[i]+1)){
  const m=M[i],x=B.map((b,j)=>(b&m)|((B[j-1]??0)&~m)),y=B.map((b,j)=>(b&~m)|((B[j-1]??0)&m));
  if(rec(x,s-step[i],h-1)&&rec(y,s-step[i],h-1)){mem.set(K,true);return true;}
 }
 mem.set(K,false);return false;
 }
 return rec([all,0,0],S-1,9);
}
const baseLabels=L.filter(x=>x<10000),reserve=L.filter(x=>x>=10000);
function subset(V,n,f,j=0,A=[]){if(!n)return f(A);for(let i=j;i<=V.length-n;i++)if(subset(V,n-1,f,i+1,[...A,V[i]]))return true;return false;}

const siteLabels=new Map([[37,[10200,10201]],[46,[10300]],[64,[10400,10401,10402]],[70,[10500,10501,10502]],[161,[10900,10901]]]);
const early=[10200,10201,10300,10900,10901], basics=reserve.filter(x=>!early.includes(x));
if(subset(basics,5,q=>adap(basics.filter(x=>!q.includes(x)))))throw Error('five too many');
if(!adap([]))throw Error('witness');
const need=X.map((x,i)=>{const j=W.findIndex(([z])=>z===x);return j>=0?p.a[j]:Math.max(0,5-d[i]);});
const bank=p.pairs.map(([p,x,y])=>{need[X.indexOf(x)]--;need[X.indexOf(y)]--;return [p,x];});
let cap=170;for(const x of [64,64,64,70,70,70]){const i=X.indexOf(x);if(!need[i])throw Error('unfitted');need[i]--;while(!prime(++cap)){}bank.push([cap,x]);}
if(cap!==197)throw Error('first six singleton primes');
for(const [i,x] of X.entries())while(need[i]>0){while(!prime(++cap)){}bank.push([cap,x]);need[i]--;}
if(bank.length!==561||cap!==4297||bank.some(([p,x])=>!prime(p)||!legal(p,x))||
 new Set(bank.map(x=>x[0])).size!==561)throw Error('physical bank');
for(const x of [64,70])for(const p of Q)if((X.includes(x+p)||X.includes(x-p))&&legal(p,x))throw Error('early guard possible');

```
