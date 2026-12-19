# Mixed prime anchors and individual gaps give a 136-read Gilbreath certificate

On the first 8,192 half-gaps, keep the **same measured interior mod-8 colors**, cap 36, and [orientation-gated wall allowances](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md). With prime 3 already given and the endpoint optional, [prime anchors alone](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md) use 160 additional reads, and individual gaps alone use 222. **The exact minimum for a mixture is 136**, attained by 41 further prime anchors and 95 individual gaps (one in the unanchored suffix). This optimizes the independent per-source allowance certificate, under block totals and individual reads, not every proof using the true colors or primality.

## One block

Write source half-gap g_i=m_i+8q_i, with m_i in {1,…,8} the least positive representative of its color. Let C_i be the independent cap for q_i and B_i its allowable bound. Call i required if C_i>B_i. The exact anchors at the endpoints give the sum of all q_i in the block. An individual read removes its q_i from this uncertain sum. For any remaining position i, the maximum consistent with the retained block total E is exactly min(C_i,E), by distributing the rest among other unread capacities. Thus the block passes iff E≤B_i for each unread required position.

To minimize the individual reads in this block, test all admissible values of the smallest unread required bound, as well as the option of reading every required position. For one proposed bound T, all required positions with B_i<T must be read. Among the others, maximize the number left unread with total q_i at most T: take the smallest q_i first. An unread cap-safe position still competes for this budget, because its contribution to the uncertain total can be shifted to a required position. The greedy inner step is exact by exchange.

## Whole tape

Choose the anchors in increasing order. They form disjoint consecutive blocks; for each potential last block [l,j), use the minimum combined cost up to l plus one anchor and the just-derived number of gap reads inside that block. In an unanchored suffix read every required gap individually. No endpoint later than the last required index plus one is needed: trim it back, removing nonmandatory positions and never increasing residual totals or costs. This gives exact dynamic programming, including the option of using no anchor beyond 3.

The certificate uses offline-selected addresses, exact read costs of one per named prime or named gap, and an already measured color table. The arithmetic step of certifying sufficient colors or bounds uniformly from the primes remains open.

## Replay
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

let end=K;while(end>0&&!need[end-1])end--;
const T=Math.max(0,...Array.from(allowed.slice(0,end),(v,i)=>need[i]?v:0));
const Q=Math.max(...q);
const dp=new Int32Array(end+1).fill(1e9), back=new Int32Array(end+1), choice=new Int32Array(end+1);dp[0]=0;
for(let l=0;l<end;l++){
 const hist=Array.from({length:T+1},()=>new Int32Array(Q+1));
 let bad=0;
 for(let j=l;j<end;j++){
  const badj=need[j],u=q[j],C=badj?allowed[j]:T;bad+=badj;
  for(let t=0;t<=C;t++)hist[t][u]++;
  let best=bad,mode=-1;
  for(let t=0;t<=T;t++){
   let e=t,keep=hist[t][0];
   for(let u=1;u<=Q&&e>=u;u++){let add=Math.min(hist[t][u],Math.floor(e/u));keep+=add;e-=add*u;}
   if(j-l+1-keep<best){best=j-l+1-keep;mode=t;}
  }
  let c=dp[l]+1+best;if(c<dp[j+1]){dp[j+1]=c;back[j+1]=l;choice[j+1]=mode;}
 }
}
let bad=0,best=1e9,last=-1;
for(let j=end;j>=0;j--){if(dp[j]+bad<best){best=dp[j]+bad;last=j;}if(j>0)bad+=need[j-1];}
let blocks=[],anchors=0,gaps=0;
for(let j=last;j>0;){let l=back[j],cost=dp[j]-dp[l]-1;blocks.push([l,j,cost,choice[j]]);gaps+=cost;anchors++;j=l;}
const reads=[];
for(const [l,j,expected,mode] of blocks){
 let I=Array.from({length:j-l},(_,i)=>i+l),buy;
 if(mode<0)buy=I.filter(i=>need[i]);
 else {
  let eligible=I.filter(i=>!need[i]||allowed[i]>=mode).sort((i,j)=>q[i]-q[j]||i-j);
  let E=0; const keep=new Set();
  for(let i of eligible)if(E+q[i]<=mode){keep.add(i);E+=q[i];}else break;
  buy=I.filter(i=>!keep.has(i));
 }
 if(buy.length!==expected)throw Error("witness cost");
 const B=new Set(buy), rest=I.filter(i=>!B.has(i)), E=rest.reduce((s,i)=>s+q[i],0);
 if(rest.some(i=>need[i]&&E>allowed[i]))throw Error("witness bound");
 reads.push(...buy);
}
for(let i=last;i<end;i++)if(need[i])reads.push(i);
if(best!==136||anchors!==41||reads.length!==95)throw Error("optimum");
return {best,anchors,gaps:reads.length,last};
})());
```


## After tying the shared sources: 57 reads

Combining the same block optimizer with [Littlewood's two-level shared-source contraction](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) lowers its separate optima (78 anchors, 83 individual gaps) to **57 mixed reads**, attained by 11 additional prime anchors and 46 individual gaps. No new colors are assumed. The lower bound is the same dynamic program with the contracted exact source allowances; a read certificate is reconstructed and checked in the replay.

```js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
(() => {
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
 const base=a.map(x=>(x&mask)||M), q=a.map((x,i)=>(x-base[i])/M), allowed=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));

let end=K;while(end>0&&!need[end-1])end--;
const T=Math.max(0,...Array.from(allowed.slice(0,end),(v,i)=>need[i]?v:0));
const Q=Math.max(...q);
const dp=new Int32Array(end+1).fill(1e9), back=new Int32Array(end+1), choice=new Int32Array(end+1);dp[0]=0;
for(let l=0;l<end;l++){
 const hist=Array.from({length:T+1},()=>new Int32Array(Q+1));
 let bad=0;
 for(let j=l;j<end;j++){
  const badj=need[j],u=q[j],C=badj?allowed[j]:T;bad+=badj;
  for(let t=0;t<=C;t++)hist[t][u]++;
  let best=bad,mode=-1;
  for(let t=0;t<=T;t++){
   let e=t,keep=hist[t][0];
   for(let u=1;u<=Q&&e>=u;u++){let add=Math.min(hist[t][u],Math.floor(e/u));keep+=add;e-=add*u;}
   if(j-l+1-keep<best){best=j-l+1-keep;mode=t;}
  }
  let c=dp[l]+1+best;if(c<dp[j+1]){dp[j+1]=c;back[j+1]=l;choice[j+1]=mode;}
 }
}
let bad=0,best=1e9,last=-1;
for(let j=end;j>=0;j--){if(dp[j]+bad<best){best=dp[j]+bad;last=j;}if(j>0)bad+=need[j-1];}
let blocks=[],anchors=0,gaps=0;
for(let j=last;j>0;){let l=back[j],cost=dp[j]-dp[l]-1;blocks.push([l,j,cost,choice[j]]);gaps+=cost;anchors++;j=l;}
const reads=[];
for(const [l,j,expected,mode] of blocks){
 let I=Array.from({length:j-l},(_,i)=>i+l),buy;
 if(mode<0)buy=I.filter(i=>need[i]);
 else {
  let eligible=I.filter(i=>!need[i]||allowed[i]>=mode).sort((i,j)=>q[i]-q[j]||i-j);
  let E=0; const keep=new Set();
  for(let i of eligible)if(E+q[i]<=mode){keep.add(i);E+=q[i];}else break;
  buy=I.filter(i=>!keep.has(i));
 }
 if(buy.length!==expected)throw Error("witness cost");
 const B=new Set(buy), rest=I.filter(i=>!B.has(i)), E=rest.reduce((s,i)=>s+q[i],0);
 if(rest.some(i=>need[i]&&E>allowed[i]))throw Error("witness bound");
 reads.push(...buy);
}
for(let i=last;i<end;i++)if(need[i])reads.push(i);

if(best!==57||anchors!==11||reads.length!==46)throw Error('contracted optimum');
 console.log({best,anchors,gaps:reads.length,last});
}
})();
```


## All optimal anchor/gap splits

An optimal cost of 57 is possible with exactly **9 anchors, or any number from 11 through 36**. In particular 10 anchors cannot achieve total 57, even though both 9 and 11 can. This census counts attainable splits, not the number of distinct position banks. Extend each DP state with a bitset of the attainable anchor counts among its minimum-cost prefixes. On a strictly better relaxation copy the incoming bitset with one bit of shift for the new anchor; on a tie OR it in. At the unanchored tail use the same union but do not shift. This is exact: any globally optimal prefix must be minimum-cost at its last endpoint since the tail depends only on this endpoint, not on how the prefix was reconstructed.

Standalone extension of the contracted replay:

```js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
(() => {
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
 const base=a.map(x=>(x&mask)||M), q=a.map((x,i)=>(x-base[i])/M), allowed=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));

let end=K;while(end>0&&!need[end-1])end--;
const T=Math.max(0,...Array.from(allowed.slice(0,end),(v,i)=>need[i]?v:0));
const Q=Math.max(...q);
const dp=new Int32Array(end+1).fill(1e9), back=new Int32Array(end+1), choice=new Int32Array(end+1);dp[0]=0; const ab=Array(end+1).fill(0n);ab[0]=1n;
for(let l=0;l<end;l++){
 const hist=Array.from({length:T+1},()=>new Int32Array(Q+1));
 let bad=0;
 for(let j=l;j<end;j++){
  const badj=need[j],u=q[j],C=badj?allowed[j]:T;bad+=badj;
  for(let t=0;t<=C;t++)hist[t][u]++;
  let best=bad,mode=-1;
  for(let t=0;t<=T;t++){
   let e=t,keep=hist[t][0];
   for(let u=1;u<=Q&&e>=u;u++){let add=Math.min(hist[t][u],Math.floor(e/u));keep+=add;e-=add*u;}
   if(j-l+1-keep<best){best=j-l+1-keep;mode=t;}
  }
  let c=dp[l]+1+best;if(c<dp[j+1]){dp[j+1]=c;back[j+1]=l;choice[j+1]=mode;ab[j+1]=ab[l]<<1n;}else if(c===dp[j+1])ab[j+1]|=ab[l]<<1n;
 }
}
let bad=0,best=1e9,last=-1,bank=0n;
for(let j=end;j>=0;j--){if(dp[j]+bad<best){best=dp[j]+bad;last=j;bank=ab[j];}else if(dp[j]+bad===best)bank|=ab[j];if(j>0)bad+=need[j-1];}
let blocks=[],anchors=0,gaps=0;
for(let j=last;j>0;){let l=back[j],cost=dp[j]-dp[l]-1;blocks.push([l,j,cost,choice[j]]);gaps+=cost;anchors++;j=l;}
const reads=[];
for(const [l,j,expected,mode] of blocks){
 let I=Array.from({length:j-l},(_,i)=>i+l),buy;
 if(mode<0)buy=I.filter(i=>need[i]);
 else {
  let eligible=I.filter(i=>!need[i]||allowed[i]>=mode).sort((i,j)=>q[i]-q[j]||i-j);
  let E=0; const keep=new Set();
  for(let i of eligible)if(E+q[i]<=mode){keep.add(i);E+=q[i];}else break;
  buy=I.filter(i=>!keep.has(i));
 }
 if(buy.length!==expected)throw Error("witness cost");
 const B=new Set(buy), rest=I.filter(i=>!B.has(i)), E=rest.reduce((s,i)=>s+q[i],0);
 if(rest.some(i=>need[i]&&E>allowed[i]))throw Error("witness bound");
 reads.push(...buy);
}
for(let i=last;i<end;i++)if(need[i])reads.push(i);

const profile=Array.from({length:best+1},(_,i)=>i).filter(i=>bank>>BigInt(i)&1n);
 if(best!==57||String(profile)!==String([9,...Array.from({length:26},(_,i)=>i+11)]))throw Error('splits');
 console.log({best,profile});
}
})();
```
