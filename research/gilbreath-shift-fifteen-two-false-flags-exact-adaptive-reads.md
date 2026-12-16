# A second false flag can remove the need to read any flags

The [two-false-flag storage theorem](https://github.com/eliottcassidy2000/math/blob/6d484bccefdaaa4eeaf1ecc8e4a1ddaf2644bc2d/research/gilbreath-shift-fifteen-full-false-flag-storage-curve.md) gives optimal banks for the four shift-15 classes. Fix the exact named banks from that replay. Against two false flags, the adaptive budgets at actual loss limits 1, 2, 3 and 4 are **0, 0, 0, 10**. At r=4 the least largest queried prime at depth ten is **1697**. These are read bounds for those exhibited banks, not joint storage/read optima over all equally small banks.

The zero-read entries have a direct explanation: the slightly larger storage optimum happens to protect one whole base class without conditioning. At r=1 and 2 this is the first class; at r=3 it is the fourth. In contrast the exhibited smaller one-lie banks at r=2 and 3 need [three and six reads](https://github.com/eliottcassidy2000/math/blob/5bc3ea29025405f21f55cab619fefeddf37cbad1/research/gilbreath-shift-fifteen-one-lie-exact-flag-read-tolls.md). Thus raising the allowed number of lies can decrease the read cost on a storage-optimal bank: it forces spending storage on unconditional survival. This does not contradict monotonicity when the bank is held fixed.

At r=4, every feasible killing support has four labels; there are only 17 relevant query labels. As before, all other true worlds kill no class, and outside labels give a constant true reply in the dangerous worlds. Track worlds with zero, one, and two lies spent separately. Stop if there is still a class not killed by any remaining dangerous world. Otherwise try each fresh query and require both children to win. This proves nine reads impossible, constructs ten, and checks the least available prime cap at that depth. We do not need to identify the erased set, and this is not a ten-prime occurrence result.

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
 let best=Infinity,result=null,baseFloor=Infinity,states=0;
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
  if(n+base-Q.length>=best)return;
  if(j<N){for(let v=L[j][1];v<=L[j][2];v++){a.push(v);visit(j+1,n+v);a.pop();}return;}
  if(!noise(a,r))return;
  if(T0.some(([I,b])=>b+a.reduce((s,v,k)=>s+((I>>k&1)?v:0),0)<r+1))return;
  states++;
  const need=needs.slice(); for(const [k,i] of sites)need[X.indexOf(k)]=a[i];
  const pairs=save(need),cost=base+n-pairs.length;
  if(cost<best){best=cost;result={a:a.slice(),base,total:base+n,pairs:pairs.map(([p,i,j])=>[p,X[i],X[j]])};}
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
 return {r,best,result,cap:p,states,bank};
}



function collision(H,r,fixSite=true){
 let best=r, record=null, histogram={},rowsOut=[];
 for(const a of H[0])for(const b of H[1])for(const c of H[2])for(const d of H[3]){
  const rows=[a,b,c,d], sites=[...new Set(rows.map(z=>z[0]))];
  if(sites.length<=1)throw Error('same site');
  const L=[...new Set(rows.flatMap(z=>z[1]))],m=[0,0,0,0];let local=r;
  function go(j,count,chosen){
   if(j<L.length){go(j+1,count,chosen);rows.forEach((z,i)=>{if(z[1].includes(L[j]))m[i]++;});go(j+1,count+1,[...chosen,L[j]]);rows.forEach((z,i)=>{if(z[1].includes(L[j]))m[i]--;});return;}
   for(const x of sites)for(let k=0;k<=Math.min(count,fixSite?rows.find(z=>z[0]===x)[2]+r-5:count);k++){
    const dist=Math.max(...rows.map((z,i)=>r+count+k-2*m[i]-(z[0]===x?2*k:0)));local=Math.min(local,dist);
    if(dist<best){best=dist;record={sites:rows.map(z=>z[0]),chosen,x,k,dist,m:m.slice()};}
   }
  }
  go(0,0,[]);
  rowsOut.push([sites,local]);
  histogram[local]=(histogram[local]??0)+1;
 }
 return {r,best,record,histogram,rowsOut};
}


function reads(r,t,min,max){
 const rec=optimize(r), supports=[0,1,2,3].map(i=>W.map(([x,b])=>[
 ...P.filter((_,j)=>b[i]>>j&1),...rec.bank.filter(([p,y])=>x%p===y%p).map(([p])=>p)
 ]).filter(S=>S.length<=r));
 if(supports.flat().some(S=>S.length!==r))throw Error('not maximal support');
 const Q=[...new Set(supports.flat(2))].sort((a,b)=>a-b);
 const F=[...new Map(supports.flat().map(S=>[S.join(),S])).values()];
 const masks=F.map(S=>supports.reduce((m,L,i)=>m|(L.some(T=>T.join()===S.join())?1<<i:0),0));
 const col=Q.map(p=>F.reduce((m,S,i)=>m|(S.includes(p)?1<<i:0),0));
 const dead=U=>masks.reduce((m,x,i)=>m|(U>>i&1?x:0),0)===15;
 function adapt(n,h){
  const seen=new Map();
  function go(L,R,d){
 const U=L.reduce((s,b)=>s|b,0);
   if(!dead(U))return true;if(!d)return false;
   const key=[...L,R,d].join();if(seen.has(key))return seen.get(key);
   for(let j=0;j<n;j++)if(R>>j&1){
    const x=col[j],z=R^(1<<j);
    if(go(L.map((a,i)=>(a&x)|((L[i-1]??0)&~x)),z,d-1)&&go(L.map((a,i)=>(a&~x)|((L[i-1]??0)&x)),z,d-1)){seen.set(key,true);return true;}
   }
   seen.set(key,false);return false;
  }
  return go([(1<<F.length)-1,...Array(t).fill(0)],(1<<n)-1,h);
 }
for(let h=min;h<=max;h++){const ok=adapt(Q.length,h);if(ok){let n=0;while(!adapt(n,h))n++;return [h,Q[n-1]];}}return null;}
const want=[[0,null],[0,null],[0,null],[10,1697]];
for(let r=1;r<=4;r++)if(JSON.stringify(reads(r,2,0,10))!==JSON.stringify(want[r-1]))throw Error('read toll');
```
