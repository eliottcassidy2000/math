# Hybrid anchors and individual gaps reduce the colored wall certificate to 136 reads

In the [measured orientation-gated 8,192-gap example](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md), the optimum is **136** if one can mix exact prime anchors and individual exact half-gap reads at equal cost. One optimal certificate uses 41 anchors beyond the known prime 3 and 95 individual gaps. Compare the [160-anchor optimum with a free suffix](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md) and the 222 individual-gap optimum. These are offline necessary-and-sufficient budgets for a specified relaxation with measured interior and wall colors, not a way to find the colors from primes.

## Exact cost of a block

Use g_i=m_i+8q_i with m_i the least positive color representative. Let C_i and B_i be the quotient cap and reverse allowance, and call a site mandatory by default if C_i>B_i. An anchored block gives total Q=sum q_i. Reading some individual gaps removes their true q_i from that total, leaving R. Each unread site then has the sharp cap min(C_i,R) in the independent-cap, fixed-sum block model. The sharpness holds because whatever remains beyond that site's capped maximum can be allocated to the other unread sites; their caps admit the observed total.

There are two options. Read every default-mandatory site, or choose a threshold h (here 0 through 3). To make R≤h, all default-mandatory sites with B_i<h must first be read. Remove their measured contributions, then read the largest remaining q_i values until the remainder is at most h. This minimizes the additional count at that h by simple sorting. Trying all thresholds is exact: for any successful set of reads not covering all default-mandatory sites, take h equal to the residual R; every other necessary read and the remaining total satisfy the stated test. In the replay q_i lies in {0,1,2,3,4}, so each greedy step is a four-bucket count, not a sort.

Now apply shortest segmentation on source indices. Every anchored block costs one anchor plus its exact read cost. An optional unanchored suffix costs only the number of its default-mandatory sites. No terminal anchor after the last mandatory site is needed for the optimum: truncate such a last block to end there, retaining only its in-range reads. Its residual total cannot increase and every remaining allowance still holds. The dynamic program over all intervals to that index gives the claimed optimum. This is a joint certificate for the same reverse inequalities, not a claim of minimum over more powerful observers that retain repeated-source equality throughout the fold.

```js
console.log((() => {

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

const K0=need.lastIndexOf(1)+1,dp=new Int16Array(K0+1).fill(30000),last=new Int16Array(K0+1),kread=new Int16Array(K0+1),policy=new Int16Array(K0+1);
dp[0]=0;
for(let i=0;i<K0;i++){
 const count=Array.from({length:4},()=>new Int16Array(5)), fr=new Int16Array(4), fq=new Int16Array(4);
 let total=0,mandatory=0;
 for(let j=i;j<K0;j++){
  const value=q[j], b=need[j]?allowed[j]:4;
  total+=value;mandatory+=need[j];
  let best=mandatory,t=-1;
  for(let h=0;h<4;h++){
   const C=count[h];if(b<h){fr[h]++;fq[h]+=value}else C[value]++;
   let k=fr[h], debt=total-fq[h]-h;
   for(let s=4;s>0&&debt>0;s--){
    const z=Math.min(C[s],Math.ceil(debt/s));debt-=s*z;k+=z;
   }
   if(debt<=0&&k<best){best=k;t=h}
  }
  const v=dp[i]+1+best;
  if(v<dp[j+1]){dp[j+1]=v;last[j+1]=i;kread[j+1]=best;policy[j+1]=t;}
 }
}
let best=dp[K0],start=K0,suffix=0;
for(let i=K0-1;i>=0;i--){suffix+=need[i];if(dp[i]+suffix<best){best=dp[i]+suffix;start=i}}
const batches=[],i0=start;
for(let i=start;i>0;){batches.push([last[i],i,kread[i],policy[i]]);i=last[i]}
batches.reverse();
return {best,anchors:batches.length,individual:best-batches.length,start:i0,first:batches.slice(0,10),last:batches.slice(-8),costCheck:batches.reduce((s,b)=>s+1+b[2],0)+need.slice(i0).reduce((a,b)=>a+b,0)};
})());
```

## Shared-source contraction: 57 reads

Replacing the one-level allowances by [Littlewood's two-level cancellation allowances](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) gives a **57-read optimum**: 11 prime anchors and 46 individual exact gaps. The last anchor is after gap 3674; individual reads also cover the mandatory portion of the unanchored suffix. This improves the contracted observer's 78 anchor-only and 83 gap-only counts while keeping exactly the same mod-8 color input. Here is the standalone replay with the allowance pass replaced:

```js
console.log((() => {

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
const base=a.map(x=>(x&7)||8), q=a.map((x,i)=>(x-base[i])/8);
const need=a.map((x,i)=>+(Math.floor((H-(x&7))/8)>A[i]));
const allowed=Int16Array.from(A,(b,i)=>b-(base[i]===8?1:0));

const K0=need.lastIndexOf(1)+1,dp=new Int16Array(K0+1).fill(30000),last=new Int16Array(K0+1),kread=new Int16Array(K0+1),policy=new Int16Array(K0+1);
dp[0]=0;
for(let i=0;i<K0;i++){
 const count=Array.from({length:4},()=>new Int16Array(5)), fr=new Int16Array(4), fq=new Int16Array(4);
 let total=0,mandatory=0;
 for(let j=i;j<K0;j++){
  const value=q[j], b=need[j]?allowed[j]:4;
  total+=value;mandatory+=need[j];
  let best=mandatory,t=-1;
  for(let h=0;h<4;h++){
   const C=count[h];if(b<h){fr[h]++;fq[h]+=value}else C[value]++;
   let k=fr[h], debt=total-fq[h]-h;
   for(let s=4;s>0&&debt>0;s--){
    const z=Math.min(C[s],Math.ceil(debt/s));debt-=s*z;k+=z;
   }
   if(debt<=0&&k<best){best=k;t=h}
  }
  const v=dp[i]+1+best;
  if(v<dp[j+1]){dp[j+1]=v;last[j+1]=i;kread[j+1]=best;policy[j+1]=t;}
 }
}
let best=dp[K0],start=K0,suffix=0;
for(let i=K0-1;i>=0;i--){suffix+=need[i];if(dp[i]+suffix<best){best=dp[i]+suffix;start=i}}
const batches=[],i0=start;
for(let i=start;i>0;){batches.push([last[i],i,kread[i],policy[i]]);i=last[i]}
batches.reverse();
return {best,anchors:batches.length,individual:best-batches.length,start:i0,first:batches.slice(0,10),last:batches.slice(-8),costCheck:batches.reduce((s,b)=>s+1+b[2],0)+need.slice(i0).reduce((a,b)=>a+b,0)};
}
})());
```
