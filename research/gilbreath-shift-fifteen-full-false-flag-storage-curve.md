# Shift 15: the full storage curve for false erasure flags

**Exact for the four sharp classes of this core.** Let r≥5 be the maximum number of actual lost odd-prime buckets. Let t be the maximum number of incorrect binary erasure flags, and allow each flag to be read only once. The decoder may select a surviving class after reading the flags. The minimum number of shared reserve primes is

| Incorrect flags t | Extra primes |
|---|---:|
| 0 | 161r−90 |
| 1 through r−3 | 161r−85 |
| r−2 | 161r−84 |
| at least r−1 | 161r−81 |

The optimal cap is the last of this many consecutive primes above 109. At r=5 the four caps are 5653, 5689, 5693, 5717. As an additional finite comparison, at r=1,2,3,4 and t=2 the exact prices are **103, 248, 404, 561** (caps 743, 1787, 3019, 4297). The theorem concerns storage and decodability, not the minimum number of reads or primality of the ten endpoints.

## Inputs and a uniform seed

Use the [noiseless recourse construction](https://github.com/eliottcassidy2000/math/blob/ac3a47f23a4947e87d44cfc9c188089b871b1ae6/research/gilbreath-shift-fifteen-post-erasure-class-choice.md), the [one-false-flag storage optimum](https://github.com/eliottcassidy2000/math/blob/08880ac380fa162e38011bf8aa1631016975bfdb/research/gilbreath-shift-fifteen-one-false-erasure-flag.md), and the [reduction to saturated dangerous loss sets in the read-toll note](https://github.com/eliottcassidy2000/math/blob/5bc3ea29025405f21f55cab619fefeddf37cbad1/research/gilbreath-shift-fifteen-one-lie-exact-flag-read-tolls.md). The basic constants still come from the same four CRT completions, not from treating the completions as independent.

For r≥5, the one-false-flag singleton and fixed-site lower bounds are met componentwise. The variable-site demands at r=5 in site order 13,31,37,46,64,70,72,120,153,161 are

    2,0,3,2,4,4,5,5,5,3.

Use the exhibited optimal 720-prime reserve for r=5; at each subsequent rung add one fresh singleton per site. This preserves all ten double hits and yields exactly the stated vector plus r−5 per variable site. All sites common to the four choices are safe under r actual losses. For the ten variable sites, every support that can fail in any class has size exactly r. Those at a given site share its reserve labels; reserve labels from distinct variable sites are disjoint. No site alone can fail in all four classes. These statements follow by adding r−5 to each actual support and are checked at the seed.

## Four-world radius and the collision graph

For each class choose a world that kills it. In the seed family such a world must be one entire size-r support, since the true fault budget is r. A common false report is precisely a binary word in the intersection of the Hamming balls about those four worlds. Ignore coordinates outside the union of the four worlds; setting any of those bits to zero cannot increase any distance. The cost of this collision is the minimum over reports Y of the maximum of the four Hamming distances.

There are only 400 tuples of dangerous supports. To compute the minimum for any tuple, first choose which base-prime bits appear in Y. For reserve bits, one can restrict to reports using labels at at most one selected site. If the report includes reserve labels from two different sites, delete one from each. For a world rooted at either site, deleting the relevant true bit and the other false bit leaves its distance unchanged. Every other world gets closer by two. Repeat. For the single remaining site, the number k of report bits from its reserves need never exceed the number of reported base bits: an off-site world would then have distance larger than the r obtained with the empty report. This produces both an exact finite calculation at r=5 and a finite relaxation valid for arbitrarily large reserve counts.

The two calculations give the same offset from r in **every** tuple. Exactly 8 tuples collide at radius r−2, 256 at r−1, and 136 at r. For example, use sites (13,13,13,46) in class order and report just {3,11}; each world is r−2 away. Thus the single-flag optimum already works for every t≤r−3, with no extra guards in that entire band.

## What an additional incidence buys

An additional hit at a variable site eliminates all of its formerly dangerous worlds. Conversely, every feasible noisy bank for t≥1 must meet the one-flag componentwise lower floor. If none of the sites in a bad tuple receives an extra hit, the tuple persists: label names can change but its incidence patterns cannot change because reserve labels for distinct variable sites are disjoint. So the exact number of extra incidences required is the transversal number of the site sets of the offending tuples. Charge one per new incidence above 161r−75, less at most ten useful double labels. To attain that lower bound, use the ten double hits of the seed construction and attach a single fresh label at each site in an optimal transversal. Every prime in the initial segment after 109 is used.

* At t=r−2 the minimal site sets are the edges {13,46} and {31,46}. The unique one-site optimum is **46**.
* At t=r−1 the smallest transversal has size four. One choice is **{31,37,46,64}**.
* At t≥r every tuple is bad. The same four sites hit all of them (in fact they make class 4 safe in all worlds), so the optimum stays four.

These bounds allow adaptive readers in the lower bound: a common full transcript is also common to every once-only adaptive reader. The upper bound may use the whole report. The exact lower toll for reading only part of it is a different question.

## General report-distance formula

For a fixed failure support S with |S|≤r, write k=|S outside Y| for a reported set Y. The nearest legal fault set containing S has distance

    k + max(0, |Y| + k − r).

Indeed it must add k missing labels and then drop the excess elements of Y outside S to fit in the budget; both edits are attainable. For t false flags, a report with |Y|=r+j can therefore make this site fail only if k≤min(t, floor((t−j)/2)). For t=2 there are exactly three effective ceilings: allow two omissions with report size at most r−2, one omission with size at most r, or zero omissions with size at most r+2. At each ceiling choose one support per class with support size at most r and minimize the report union using the corresponding omission capacities. This gives the small-r table by exact reserve optimization.

Three archive transfers: [rooted Burnside fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) motivate keeping class multiplicities rather than merging identical-looking sites; [all proper faces and the missing joint direction](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivates the actual four-way collision test; the [dyadic clock and its Smith defect](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivates recording the cap and storage as distinct arithmetic quantities.

## Replays

Take the [common-bank setup](https://github.com/eliottcassidy2000/math/blob/8bc4948a51d0ad4e5e0db4d40a54d14bd31aa8ab/research/gilbreath-shift-fifteen-four-class-universal-reserve-price.md) up to, but not including, function bank. Append the following. It constructs the two-lie seed independently, verifies actual residue legality and all tuple inequalities, and then checks the whole parametric spectrum by comparing finite and unbounded single-site report capacities.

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
 return {r,best,result,cap:p,states};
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

const costs=[[103,743],[248,1787],[404,3019],[561,4297],[720,5689]];
const v=costs.map(([a,p],i)=>{const z=optimize(i+1);if(z.best!==a||z.cap!==p)throw Error('two-lie optimum');return z;});
const a=v[4].result.a;
if(a.join()!=='2,0,3,2,4,4,5,5,5,3'||v[4].result.pairs.length!==10)throw Error('seed');
const H=[0,1,2,3].map(i=>W.map(([x,b],j)=>[x,P.filter((_,k)=>(b[i]>>k)&1),a[j]]).filter(([,S,x])=>S.length+x<=5));
if(H.flat().some(([x,S,y])=>S.length+y!==5))throw Error('not saturated');
const finite=collision(H,5), relax=collision(H,5,false);
if(JSON.stringify(finite.histogram)!=='{"3":8,"4":256,"5":136}'||finite.rowsOut.some(([_,s],i)=>s!==relax.rowsOut[i][1]))throw Error('not stable');
const cand=[...new Set(H.flat().map(([x])=>x))].sort((a,b)=>a-b);
const out=[3,4,5].map(t=>{
 const S=finite.rowsOut.filter(([_,r])=>r<=t).map(([s])=>s.reduce((k,x)=>k|1<<cand.indexOf(x),0));
 const tight=[...new Set(S)].filter(a=>!S.some(b=>b!==a&&(a&b)===b));
 let n=20,mins=[];
 for(let m=0;m<1<<cand.length;m++){if(tight.some(s=>!(s&m)))continue;const v=cand.filter((x,i)=>m>>i&1);if(v.length<n){n=v.length;mins=[];}if(v.length===n)mins.push(v);}
 return {t,n,mins};});
if(out.map(x=>x.n).join()!=='1,4,4'||JSON.stringify(out[0].mins)!=='[[46]]'||!out[2].mins.some(v=>v.join()==='31,37,46,64'))throw Error('bad transversal');

```
