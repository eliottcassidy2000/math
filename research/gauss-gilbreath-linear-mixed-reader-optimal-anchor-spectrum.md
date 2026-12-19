# A 26-state mixed Gilbreath reader and the optimal anchor spectrum

**Correction:** the earlier 57-read calculation used a two-row shortcut that accepted equal child signs. In ordered coordinates the middle term cancels only for opposite signs: (5,3,1) gives apex 0, not 4. We withdraw 57 and its reported split spectrum. Neither is certified for the contracted observer. The uncontracted directed observer is unaffected.

On the uncontracted directed observer the exact optimum is **136 total reads**, and **every anchor count from 41 through 112** occurs at total 136; no others occur. The same 26-state algorithm replaces the quadratic segmentation step.

Prime 3 is given; a final anchor is optional. The time improvement is for processing source allowances already obtained from the measured interior colors, not for generating those colors or computing their reverse allowances. The infinite conjecture remains open.

## Forget the exact histogram, keep only what can remain unread

Write a source half-gap as m_i+8q_i in its least-positive residue class. At a proposed block residual allowance t, every cap-insufficient site whose allowance is below t must be queried. Among all other positive q_i, the best set to leave unread consists of as many of the smallest q_i as fit into t. A block can therefore be priced while scanning left to right: charge one for every positive q_i or mandatory zero, then deduct the size of the best retained set when closing the anchor. In each bucket for value w≥1, retain only its multiplicity capped at floor(t/w). More copies cannot alter the refund, now or after a later insertion. Values q_i=0 that are optional cost nothing and need no state. There is a separate mode for querying every cap-insufficient site, with no refund and one trivial state.

For t=0,1,2,3 the numbers of histogram states are 1,2,6,16. Including the separate mode gives 26 states. A partial block needs only its mode, capped histogram, and paid cost so far. At each source, allow a new block to start from the optimal completed prefix; advance all open states; and use any state to close a block by paying one anchor and subtracting its refund. Same-state higher costs can be discarded since all future changes to cost depend only on the state. At any completed prefix leave the remainder unanchored by paying for all its marked sources individually. A final anchor beyond the last marked site can be brought back to its boundary without adding a read. This proves exactness and O(n) operations for the minimum with these fixed caps. No quadratic block table is needed (the [uncontracted baseline](https://github.com/eliottcassidy2000/math/blob/d330bfd68b9bc1fd6b6f80595a6cbff8a51276be/research/gauss-gilbreath-exact-mixed-anchor-gap-budget.md) checked 8,370,186 blocks).

For the spectrum, attach a bitset with bit j meaning that the optimum to that state is attainable with j anchors. A tied merge is bitwise union, a close shifts by one, and an open transition leaves the number unchanged. Any locally more expensive prefix cannot occur in a globally optimal plan of any anchor count: replacing it by the cheaper prefix would beat the global optimum. Thus discarding it loses no point of the globally optimal spectrum. The additional cost is bitset arithmetic, not an assertion of linear bit complexity for arbitrary spectra.

This combines the [marked witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [retimed eleven-wheel guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md), and [transport first-crossing compression](https://github.com/eliottcassidy2000/math/blob/ba7dbff2c6ca051aa63ae0818c4acbf7a93f33ba/research/rule126-transport-frontier-linear-prefix-deque.md): keep the test's future-relevant state and let redundant past choices coalesce, but preserve identities when the question asks for an exact mix of query types.

## Standalone replay (uncontracted directed observer)

```js
const result=(()=>{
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
return lin(need,allowed,q);
})();
if(result.best!==136||result.counts.join()!==Array.from({length:72},(_,i)=>i+41).join())throw Error('spectrum');
console.log(result);
```
