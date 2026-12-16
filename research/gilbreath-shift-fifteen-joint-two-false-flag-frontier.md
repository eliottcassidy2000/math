# Four losses and two false flags: the joint storage/read frontier

Fix the four sharp shift-15 CRT completions. At most four odd-prime buckets are actually lost, and at most two queried erasure flags are wrong, with no physical label read twice. The decoder need only choose a class that survives. Optimize over the common reserve bank, not just its readout.

| Extra reserve primes | Least worst-case adaptive reads | Least fixed reads | Least possible reserve cap |
|---:|---:|---:|---:|
|561|9|11|4297|
|562|6|6|4327|
|563|0|0|4337|

Less than 561 reserve primes is impossible. The least largest **queried** prime for depth six with 562 reserve primes is **181**, and the same cap permits six fixed reads. This is about the four classes, not about all cap-109 completions and not an endpoint primality witness.

## From named banks to an exact joint search

The [two-flag storage theorem](https://github.com/eliottcassidy2000/math/blob/6d484bccefdaaa4eeaf1ecc8e4a1ddaf2644bc2d/research/gilbreath-shift-fifteen-full-false-flag-storage-curve.md) gives a 561-prime optimum, and the [named-bank read analysis](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/gilbreath-shift-fifteen-two-false-flags-exact-adaptive-reads.md) prices that specific optimum at 10 adaptive reads. The second optimal profile drops this to **9**.

At a fixed budget, every constant site must have enough protection to be unconditionally safe. At each variable site, truncate its number of reserve incidences to the first count at which all four classes are safe there. Truncation does not change any potentially failing class support. Reserve labels are disjoint across distinct variable sites, so before assigning their names the read problem depends only on these ten counts. In particular the incidences on constant sites cannot affect decision depth. Keep all feasible count profiles through budget 562, using the exact two-lie tuple test, then lower-bound the number of primes by total required incidences minus the maximum matching of prime-labelled double hits. The filtered profiles all realize this price: their matches use all ten small double labels, and every remaining incidence is filled with a distinct prime above 170. There are exactly **two** count profiles at 561 and **nine** new ones at 562.

For every surviving profile, the only dangerous true loss sets are full supports of size four. Record one such world with the classes it kills. Labeled query coordinates with the same truth column across these worlds can be grouped by type, but keep the exact multiplicity, since no coordinate may be reread. A constant truth column is unnecessary: delete the query and simulate its truthful answer, which any successful strategy already handles. The adaptive recursion tracks which dangerous worlds remain possible at zero, one and two spent lies plus the unused count of each column type. A leaf is legal iff some class survives every remaining world. For fixed reads, enumerate count vectors and union the killed classes on each radius-two neighborhood of a projected truth word. Both lower and upper bounds are therefore finite checks of the original selection game, not of a stricter decoding problem.

In variable-site order 13,31,37,46,64,70,72,120,153,161 the profiles and read optima are:

```
561 : 1,0,2,2,3,3,4,4,4,2  -> 10 adaptive, 12 fixed
562 : 1,0,2,2,3,3,4,4,4,3  -> 10,10
562 : 1,0,2,2,3,4,4,4,4,2  ->  8,10
562 : 1,0,2,2,4,3,4,4,4,2  ->  7,7
562 : 1,0,3,2,3,3,4,4,4,2  ->  9,9
561 : 2,0,2,1,3,3,4,4,4,2  ->  9,11
562 : 2,0,2,1,3,3,4,4,4,3  ->  9,10
562 : 2,0,2,1,3,4,4,4,4,2  ->  6,6
562 : 2,0,2,1,4,3,4,4,4,2  ->  7,7
562 : 2,0,2,2,3,3,4,4,4,2  ->  8,10
562 : 2,0,3,1,3,3,4,4,4,2  ->  8,9
```

At 563, protecting one preselected class is already possible: the [subfamily exact comparison](https://github.com/eliottcassidy2000/math/blob/97696b2e789fa167f370b121b84ceb7ee5549203/research/gilbreath-shift-fifteen-recourse-subfamily-exact-cost.md) gives this price for a size-one family, so the larger error budget cannot induce a read.

## Naming the six physical reads

In the unique depth-six profile, losing one of the three columns at site 64 from the menu raises the optimal adaptive depth to seven, even if every other column remains readable. All three reserve labels at 64 are singletons: no prime above 109 can link 64 to another site in the interval. The ten small reserve primes through 170 are already spent on double hits, since all 562-budget realizations of this depth-six profile require ten double hits. Thus three readable guards at 64 force cap at least 181, the third prime after 170. Assign those three guards to 173, 179 and 181. The fixed bank **3, 5, 11, 173, 179, 181** works. The other singleton assignments still use the first primes after 181, so the reserve cap remains 4327.

Archive perspectives: the [marked square-sum 343 clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) separates physical endpoints from orbit counts; [rooted cycle codes](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keep separate physical contacts even when a folded trace encodes them together; the [guarded 998001 atlas](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates grouping equal columns without merging their available slots.

## Replay

Take the [common-bank setup](https://github.com/eliottcassidy2000/math/blob/8bc4948a51d0ad4e5e0db4d40a54d14bd31aa8ab/research/gilbreath-shift-fifteen-four-class-universal-reserve-price.md) through the definition of legal, immediately before function bank. Append the following:

```js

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

const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
const candidate=optimize(4).ALL;
const out=candidate.map(({a,cost,pairs,total})=>({a,cost,pairs,total,R:readGrouped(V,a,4,2)}));
if(out.map(({cost,R})=>[cost,R.depth,R.fi].join('/')).join(',')!=='561/10/12,562/10/10,562/8/10,562/7/7,562/9/9,561/9/11,562/9/10,562/6/6,562/7/7,562/8/10,562/8/9')throw Error('frontier');
for(const {pairs,total,cost,a} of out){
 const q=new Set(pairs.map(([p])=>p)), demand=X.map((x,i)=>{const j=W.findIndex(([z])=>z===x);return j<0?Math.max(0,5-d[i]):a[j];});
 if(q.size!==10||cost!==total-10||pairs.some(([p,x,y])=>!Q.includes(p)||y-x!==p||!legal(p,x)))throw Error('stock');
 for(const [p,x,y] of pairs){demand[X.indexOf(x)]--;demand[X.indexOf(y)]--;}
 if(demand.some(n=>n<0)||demand.reduce((s,n)=>s+n,0)!==cost-10)throw Error('assignment');
}
const best=out[7];
if(readGrouped(V,best.a,4,2,[10402]).depth!==7)throw Error('cap lower');
const rr=best.R;
if(rr.groups[1].join()!=='10400,10401,10402'||rr.allFixed.some(v=>v[1]!==3)||!rr.allFixed.some(v=>v.join()==='0,3,0,1,1,1'))throw Error('cap upper');

```
