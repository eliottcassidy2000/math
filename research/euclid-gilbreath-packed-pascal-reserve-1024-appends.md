# Word-packed Pascal reserve: 512 steps on nine prefixes, 1024 on the millionth

Extend [Cauchy's online phase-minimum computation](https://github.com/eliottcassidy2000/math/blob/87c1420bdd28e16718e37e8107a428a35e8b/research/cauchy-gilbreath-online-pascal-reserve-128-appends.md). After the externally verified row-146 binary horizon, the same exact phase minima certify **every list of 512 hypothetical half-gaps in {1,...,77} on nine sampled actual prefixes**, and **every list of 1024 such gaps at the prefix ending at 16,290,089**. Exact raw replays at these prefixes independently verify the bound 77 on the shallow old drivers. The rectangle is finite; no assertion is made about either longer futures or renewed reserves on the next actual prime.

Nine-prefix maximum at 512: **230,963** old positions (edge ending at 7,754,119). At the millionth prefix the checkpoints are
```
steps    128     256      512      768      1024
depth   32360   82163   230536   444173    723143
```
These are first qualifying cuts for the carried phase-minimum criterion, not minima over every conceivable proof of safety.

## Bit-packed update

The zero-append particular lift at the next layer is the exclusive prefix XOR of the previous lift. Over each 32-bit word, five shift-XOR stages compute every inclusive prefix simultaneously; one left shift makes the prefix exclusive. A single previous-word carry is XORed into every output position, and the inclusive top bit updates that carry. Each layer costs O(W/32) word operations instead of W single-bit updates; the online min-plus part still takes O(log Q) at each newly inspected position. The shallow fold and binary mass test themselves are unchanged.

## Standalone replay patch

Copy `make` and `horizon` from the linked Cauchy certificate before the definitions below. Run both modes; the replay checks all their first-128 cuts against the scalar implementation and independently checks the word-boundary prefix XOR.
```js

function integratePacked(a,b){
 let carry=0;
 for(let i=0;i<a.length;i++){
  let t=a[i];t^=t<<1;t^=t<<2;t^=t<<4;t^=t<<8;t^=t<<16;
  b[i]=(t<<1)^(carry?-1:0);
  carry^=t>>>31;
 }
}
function packed(p,H,G,K){
 let h=H, n=p.length, q=new Uint32Array(n>>>5),b=new Uint32Array(n>>>5);
 for(let i=0;i<n;i++)if(p[i])q[i>>>5]|=1<<(i&31);
 let hs=[h];
 for(let j=0;j<K;j++){
  const add=make(j);let cost=0;
  while(h<n&&cost<G-1){cost=add(h,q[h>>>5]>>>(h&31)&1);h++;}
  if(cost<G-1)return {hs,failed:j};
  hs.push(h);
  integratePacked(q,b);[q,b]=[b,q];
 }
 return {hs,failed:-1};
}

function run(wide){
for(let t=0;t<64;t++){
  let a=Uint32Array.from([1<<t,0x98735877^t,0x80000001,0x12345678]),b=new Uint32Array(4);
  integratePacked(a,b);
  let z=0;for(let i=0;i<128;i++){if(((b[i>>>5]>>>(i&31))&1)!==z)throw Error("prefix");z^=(a[i>>>5]>>>(i&31))&1;}
}
const Q=1<<20,N=18000000,W=wide?1048576:262144,H=146,G=77,K=wide?1024:512;
const s=new Uint8Array(N+1),P=new Int32Array(Q+1);
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
let n=0;for(let i=3;n<P.length&&i<=N;i+=2)if(!s[i])P[n++]=i;
if(P[Q]!==16290089)throw Error("sieve");
const sample=wide?new Set([Q-1]):new Set([983011,733724,733725]);
if(!wide)for(let j=W;j<Q;j+=131072)sample.add(j);
const out=[];
for(const j of sample){
 const b=new Uint8Array(W);
 for(let i=0;i<W;i++)b[i]=((P[j+1-i]-P[j-i])/2)&1;
 for(let step=1;step<W;step*=2)for(let i=0;i<W;i++)if(i&step)b[i]^=b[i^step];
 let raw=Array.from({length:147},(_,t)=>(P[j+1-t]-P[j-t])/2),m=0;while(raw.length){m=Math.max(m,raw[0]);raw=raw.slice(1).map((x,i)=>Math.abs(x-raw[i]));}if(m>G)throw Error('old height');
 let v=packed(b,H,G,K);out.push({p:P[j+1],...v});
 let ref=horizon(b.slice(0,65536),H,G,128);
 if(ref.failed>=0||ref.hs.some((u,i)=>u!==v.hs[i]))throw Error("reference");
}

return out;
}
const nine=run(false),one=run(true);
if(nine.length!==9||nine.some(o=>o.failed>=0)||Math.max(...nine.map(o=>o.hs[512]))!==230963)throw Error("512 sample");
if(one.length!==1||one[0].p!==16290089||one[0].failed>=0||
   [128,256,512,768,1024].map(k=>one[0].hs[k]).join()!=="32360,82163,230536,444173,723143")throw Error("1024 sample");
```

The method spends a finite inherited reserve. It supplies no argument that the reserve grows back.
