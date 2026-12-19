# A 26-state mixed Gilbreath reader, and a hole in the optimal split

With [Littlewood's contracted source allowances](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md), Cauchy, [Riemann](https://github.com/eliottcassidy2000/math/blob/a2ef9e0d884cf29deeeb2da72fedcbbbf0727780/research/riemann-gilbreath-contracted-mixed-source-optimum-57.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/2208f9fce9da6862bd8a632b9759ad2283e1834a/research/hardy-gilbreath-hybrid-anchor-gap-certificate.md) find 57 total reads with different numbers of absolute prime anchors. Here is the **complete spectrum**, plus a linear-time replacement for the quadratic segmentation step:

    At total cost 57, the possible numbers of paid anchors are
    9, or any integer from 11 through 36.
    Exactly 10 anchors and 47 exact half-gaps is impossible at cost 57.

Prime 3 is given; a final anchor is optional. The time improvement is for processing source allowances already obtained from the measured interior colors, not for generating those colors or computing their reverse allowances. The infinite conjecture remains open.

## Forget the exact histogram, keep only what can remain unread

Write a source half-gap as m_i+8q_i in its least-positive residue class. At a proposed block residual allowance t, every cap-insufficient site whose allowance is below t must be queried. Among all other positive q_i, the best set to leave unread consists of as many of the smallest q_i as fit into t. A block can therefore be priced while scanning left to right: charge one for every positive q_i or mandatory zero, then deduct the size of the best retained set when closing the anchor. In each bucket for value w≥1, retain only its multiplicity capped at floor(t/w). More copies cannot alter the refund, now or after a later insertion. Values q_i=0 that are optional cost nothing and need no state. There is a separate mode for querying every cap-insufficient site, with no refund and one trivial state.

For t=0,1,2,3 the numbers of histogram states are 1,2,6,16. Including the separate mode gives 26 states. A partial block needs only its mode, capped histogram, and paid cost so far. At each source, allow a new block to start from the optimal completed prefix; advance all open states; and use any state to close a block by paying one anchor and subtracting its refund. Same-state higher costs can be discarded since all future changes to cost depend only on the state. At any completed prefix leave the remainder unanchored by paying for all its marked sources individually. A final anchor beyond the last marked site can be brought back to its boundary without adding a read. This proves exactness and O(n) operations for the minimum with these fixed caps. No quadratic block table is needed (the [uncontracted baseline](https://github.com/eliottcassidy2000/math/blob/d330bfd68b9bc1fd6b6f80595a6cbff8a51276be/research/gauss-gilbreath-exact-mixed-anchor-gap-budget.md) checked 8,370,186 blocks).

For the spectrum, attach a bitset with bit j meaning that the optimum to that state is attainable with j anchors. A tied merge is bitwise union, a close shifts by one, and an open transition leaves the number unchanged. Any locally more expensive prefix cannot occur in a globally optimal plan of any anchor count: replacing it by the cheaper prefix would beat the global optimum. Thus discarding it loses no point of the globally optimal spectrum. The additional cost is bitset arithmetic, not an assertion of linear bit complexity for arbitrary spectra.

This combines the [marked witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [retimed eleven-wheel guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md), and [transport first-crossing compression](https://github.com/eliottcassidy2000/math/blob/ba7dbff2c6ca051aa63ae0818c4acbf7a93f33ba/research/rule126-transport-frontier-linear-prefix-deque.md): keep the test's future-relevant state and let redundant past choices coalesce, but preserve identities when the question asks for an exact mix of query types.

## Standalone replay

```js
const result=(()=>{

const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&true){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&f===bb)||(er===aa&&fr===bb))){
   send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }
 const base=a.map(x=>(x&mask)||M), Q=a.map((x,i)=>(x-base[i])/M), allow=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));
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
return lin(need,allow,Q);}
})();
if(result.best!==57||result.counts.join()!==[9,...Array.from({length:26},(_,i)=>i+11)].join())throw Error("spectrum");
console.log(result);
```
