# Exact flag-read toll of the one-lie reserve at three and four losses

The [one-false-flag theorem](https://github.com/eliottcassidy2000/math/blob/08880ac380fa162e38011bf8aa1631016975bfdb/research/gilbreath-shift-fifteen-one-false-erasure-flag.md) optimizes storage. Fix its exhibited optimal bank, including the deterministic assignment of named backup primes. The exact worst-case number of once-only flag reads to select a surviving class is:

| Maximum actual losses | Reserve primes | Adaptive flag reads | Fixed flag reads | Least adaptive prime cap at optimum depth |
|---:|---:|---:|---:|---:|
|1|103|0|0|none|
|2|247|3|3|17|
|3|402|6|7|1217|
|4|560|7|8|1543|

This is optimal for these named reserve banks, not over alternative optimal banks. It gives a strict feedback saving at three and four losses, while verifying that the three already exhibited flags at two losses are necessary for this bank.

## Why a small state space suffices

A lost-label set that kills no class can be ignored when deciding whether a transcript permits a common survivor. Every other legal loss set must contain one complete support of a failed site. For these four banks, the replay checks that the support of any potentially failed site has exactly r labels. Thus every world that kills any class is precisely one of these complete supports, not an arbitrary extension. Each such world is stored once together with the set of classes it kills. This reduction uses the reserve's exact degrees and would be invalid for a bank with a smaller support.

Only labels appearing in these worlds need ever be queried. Excluded labels have the same true answer for every dangerous world; their true answer never improves a worst-case protocol. A reader can keep one mask for worlds with no lie spent and one for worlds with one spent. It may stop precisely when the union of killed classes of its remaining worlds misses some class. The recursion tries both answers to each fresh query. For fixed reads, enumerate the radius-one report neighborhoods of each dangerous word; for each report combine the killed-class sets of every world that could have produced it. If their union is all four, that bank is impossible. These two tests check the lower and upper read budgets and do not infer the entire loss set.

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
 const idx=[...new Set(js)],parts=idx.map(j=>js.reduce((m,v,k)=>m|((v===j)?1<<k:0),0)); 
 let avail=0;for(let h=0;h<P.length;h++)if(u>>h&1){let p=0;for(let q=0;q<4;q++)if(bs[q]>>h&1)p|=1<<q;avail|=1<<p;}
 const single=bs.map(pop); tuples.push({idx,parts,b,avail,js,single});
}
const lmem=new Map();
function spared(B){if(lmem.has(B))return lmem.get(B);const a=Array(16).fill(-99);a[0]=0;
 for(let p=1;p<16;p++)if(B>>p&1)for(let q=0;q<16;q++)if(!(q&p))a[q|p]=Math.max(a[q|p],a[q]+1);
 const v=Math.max(...a);lmem.set(B,v);return v;}
function noise(a,r){
 for(const {idx,parts,b,avail,js,single} of tuples){
   let h=b,m=avail;for(let i=0;i<idx.length;i++)if(a[idx[i]]){h+=a[idx[i]];m|=1<<parts[i];}
   if(h<r+1||h-spared(m)<r)return false;
   if(h<=r+1&&js.every((j,k)=>a[j]+single[k]<=r))return false;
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



function reads(r){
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
  function go(U,V,R,d){
   if(!dead(U|V))return true;if(!d)return false;
   const key=[U,V,R,d].join();if(seen.has(key))return seen.get(key);
   for(let j=0;j<n;j++)if(R>>j&1){
    const x=col[j],z=R^(1<<j);
    if(go(U&x,(V&x)|(U&~x),z,d-1)&&go(U&~x,(V&~x)|(U&x),z,d-1)){seen.set(key,true);return true;}
   }
   seen.set(key,false);return false;
  }
  return go((1<<F.length)-1,0,(1<<n)-1,h);
 }
 function fixed(V){
  let seen=new Map();
  for(let i=0;i<F.length;i++){
   const x=V.reduce((s,j,k)=>s|(col[j]>>i&1?1<<k:0),0);
   for(const y of [x,...V.map((_,j)=>x^1<<j)]){
    const w=(seen.get(y)??0)|masks[i];if(w===15)return false;seen.set(y,w);
   }
  }
  return true;
 }
 function search(k){
  function go(i,V){
   if(V.length===k)return fixed(V)?V.map(j=>Q[j]):null;
   for(;i<=Q.length-k+V.length;i++){const z=go(i+1,[...V,i]);if(z)return z;}return null;
  }return go(0,[]);
 }
 let h=0;while(!adapt(Q.length,h))h++;
 let n=0;while(!adapt(n,h))n++;
 let k=0,V;while(!(V=search(k)))k++;
 return [h,n?Q[n-1]:0,k,V];
}
const cases=[[0,0,0,[]],[3,17,3,[3,5,17]],[6,1217,7,[3,11,41,631,1093,1097,1217]],[7,1543,8,[5,31,41,367,1523,1531,1669,1693]]];
for(let r=1;r<=4;r++)if(JSON.stringify(reads(r))!==JSON.stringify(cases[r-1]))throw Error('budget');
```
