# Exact early single-splice census: cutoff 127 first fails at rank 22,439

On the same two-anchor million-gap indexed mod-4 panel as [the rank-22,458 obstruction](https://github.com/eliottcassidy2000/math/blob/78984fe32c72843e188ae15897ddd5d581f4677d/research/weil-gilbreath-wheel127-subhalf-rank-splice-22458.md), let E_i and L_i be the earliest and latest compatible numerical candidates at rank i. Follow the earliest compatible sequence through i−1, choose any allowed candidate x at rank i, and then use the latest sequence for the suffix. The claims concern the wall **through the newly appended gap**, not what happens farther down that suffix.

| wheel cutoff | ranks tested | ranks with any failing choice | first failing rank |
|---:|---:|---:|---:|
| 127 | 1–65,536 | 43,015 | 22,439 |
| 131 | 1–65,536 | 0 | none in this range |

Each of the 43,015 failures is realized by taking x=L_i. At 22,439 the inserted endpoints are 255,011 and 277,139, and the half-gap 11,064 leaves normalized apex 36 and full wall value 71. Both endpoints are composite (factors 271 and 373 respectively) but legal at cutoff 127. Rank 22,458 remains the first failing rank in this census with both **extremal-splice** endpoints prime; it gives the previously checked wall value 35. Neither witness is a consecutive-prime splice.

## Exact batched verifier

All possible inserted half-gaps lie in one step-two interval with endpoints (E_i−E_(i−1))/2 and (L_i−E_(i−1))/2; all have the same parity because their endings are fixed. The interval may contain noncandidates, which is harmless for ruling out failures. Its two extrema are actual eligible wheel values and can extend to the final anchor. In particular L_i is always eligible after the earliest prefix. Fold that whole interval against the exact old right-edge driver d using
```
l' = max((l-d) mod 2, l-d, d-u)
u' = max(|l-d|,|u-d|).
```
This is exact for the parity interval as a set, and an upper enclosure for the candidate subset. Evolve the point L_i separately to certify a real relaxed failure rather than just an interval failure. The full earliest reference, up to the largest tested rank, is verified binary from row 83 on, and its leading wall is verified through that depth. Hence the reference wall before each splice is one.

If the new upper endpoint U>1 at the shared reset, each later odd driver pays one unit until the image lies in {0,1}, and every later binary driver preserves that set. A later budget W certificates the new wall iff W≥U−1, for the independent interval; zero or one already succeeds. The apex r=i−1 receives drivers r=0,..,i−2. At stage r valid rank positions i start at r+2. Store these old-driver parities packed 32 positions per word; for each step `d_(r+1)(i)=d_r(i) XOR d_r(i−1)`. Accumulate all late odd-driver counts in bit planes, discarding left positions that have already terminated. This uses O(K² log K / word-size) elementary word operations in the straightforward packed implementation, rather than building a separate triangle per splice. At every rank the interval certificate either succeeds or the literal extremal point fails, making the stated existence count exact within this splice family.

At 22,439 the shared-reset accounting is 11,064−59−10,969=36. A separate backward-in-address Pascal subset transform of that exact prefix, with its own earlier row-60 reset, gives the same apex; it also checks the immediately preceding rank and the prior witness. No cutoff-131 all-ranks result follows: arbitrary earlier completions, multiple splices, later ranks, and later suffix wall values are not certified. These are relaxed finite wheel tapes. The other direction of the gap, an all-completion sufficient cutoff, is unaffected.

```js
console.log((()=>{
const N=1<<20,M=16290089,K=1<<16,R=120,div=new Uint16Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!div[q])for(let x=q*q;x<=M;x+=2*q)if(!div[x])div[x]=q;
for(let x=3;x<=M;x+=2)if(!div[x])p.push(x);if(p[N]!==M)throw Error("prime fixture");
const ans=[];
for(const P of [127,131]){
 const c=[];for(let x=3;x<=M;x+=2)if(!div[x]||div[x]>P)c.push(x);
 const E=new Int32Array(N+1),L=new Int32Array(N+1);
 for(let i=1,j=0;i<=N;i++){do j++;while((c[j]^p[i])&2);E[i]=j;}
 L[N]=c.length-1;for(let i=N-1,j=L[N];i>=0;i--){do j--;while((c[j]^p[i])&2);L[i]=j;}
 const a=new Int32Array(K),lo=new Int32Array(K+1),hi=new Int32Array(K+1),spot=new Int32Array(K+1),init=new Int32Array(K+1),pre=new Int32Array(K+1);
 for(let i=1;i<=K;i++){a[i-1]=lo[i]=(c[E[i]]-c[E[i-1]])/2;hi[i]=spot[i]=init[i]=(c[L[i]]-c[E[i-1]])/2;}
 let wall=1,roll=R;
 for(let r=0;r<R;r++){
  wall=Math.abs(wall-2*a[0]);if(wall!==1)throw Error("baseline not one: "+[P,r,wall]);
  for(let i=r+2;i<=K;i++){
   const d=a[i-2-r], l=lo[i], h=hi[i];
   lo[i]=Math.max((l^d)&1,l-d,d-h);hi[i]=Math.max(Math.abs(l-d),Math.abs(h-d));spot[i]=Math.abs(spot[i]-d);pre[i]+=d;
  }
  for(let j=0;j<K-r-1;j++)a[j]=Math.abs(a[j+1]-a[j]);
  if(!a.slice(0,K-r-1).some(x=>x>1)){roll=r+1;break;}
 }
 if(a.slice(0,K-roll).some(x=>x>1))throw Error("reset");
 const W=(K>>>5)+1, bits=new Uint32Array(W), D=Array.from({length:16},()=>new Uint32Array(W));
 for(let i=roll+2;i<=K;i++)if(a[i-2-roll])bits[i>>>5]|=1<<(i&31);
 for(let r=roll;r<=K-2;r++){
  const j=r+2,w0=j>>>5;
  for(let w=W-1;w>=w0;w--){
   const old=bits[w];let x=w===w0?old&(-1<<(j&31)):old;
   bits[w]=old ^ ((old<<1)|(w?bits[w-1]>>>31:0));
   for(let t=0;x;t++){const a=D[t][w];D[t][w]=a^x;x&=a;}
  }
  bits[w0]&=-1<<((j+1)&31);if((j&31)===31)bits[w0]=0;
 }
 let bad=[],max=0,tight=0,maybe=0,loose=0;let maxSlackSmall=Infinity;
 for(let i=1;i<=K;i++){
  let count=0;
  for(let t=0;t<16;t++)count|=((D[t][i>>>5]>>>(i&31))&1)<<t;
  const upper=hi[i]<=1?hi[i]:count>=hi[i]-1?1:hi[i]-count;
  const apex=spot[i]<=1?spot[i]:count>=spot[i]-1?1:spot[i]-count;
  if(upper>1)maybe++;if(upper>1&&apex<=1)loose++;
  if(apex>1)bad.push({i,start:c[E[i-1]],end:c[L[i]],h:init[i],pre:pre[i],W:count,apex,wall:2*apex-1,upper});
  if(apex>max){max=apex;tight=i;}
  if(i>=1000)maxSlackSmall=Math.min(maxSlackSmall,count+1-hi[i]);
 }
 ans.push({P,reset:roll,K,maybe,loose,bad:bad.length,first:bad.slice(0,4),last:bad.at(-1),max,tight,minimumMarginFrom1000:maxSlackSmall});
}
return ans;
})());
```
