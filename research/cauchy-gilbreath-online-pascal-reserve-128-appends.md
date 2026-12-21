# Online exact Pascal mass and 128 arbitrary appends

The [exact all-phase min-plus recursion](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md) can be made online: **one more tail bit changes the exact minimum in O(log L) time**, where L is the dyadic phase period. This avoids rebuilding a whole cost vector or rescanning the same interval during a binary search for each moving cut.

At recursion size L, one modified cost pair at residue i changes only the paired cost at i mod (L/2). This is true both for merging equal halves and for the min-plus elimination of an arbitrary matched bit. Store all recursion levels. Repeat the one-site update down the single affected path; at the terminal level subtract the old contribution and add the new one. The levels together use O(L) memory and start at zero. Since appending a position adds a nonnegative cost to every phase, the running minimum is monotone and the first qualifying cut is exact for the phase-mass criterion. The scan for a cut across M new positions costs O(L+M log(2L)) after the particular lift is available. Sliding removals work by decrementing the same cost entry, though the replay needs only insertions.

## Actual-prime sample

Use the established first-million binary row 146 and cap 77. For 33 selected actual prefixes, checking every possible list of **128 successive hypothetical positive half-gaps at most 77** succeeds. This means all 77^128 choices at each sampled prefix, not that an eight-digit number of histories was individually enumerated. The maximum cut endpoints across this selected sample were:

| Hypothetical appends | Maximum old depth used |
|--:|--:|
|32|6542|
|64|14313|
|96|23247|
|128|32945|

The 128-layer worst sample ends at prime 1742579. This uses only old parity after the supplied binary horizon. The sample is every 32768th old gap index from 65536 plus the three sharp one/two-gap sample indices in the earlier study; it is not all first-million prefixes. The threshold at each stage is 76 ones, which forces a new height at most 77 to cool, uniformly over the whole box. The [genuine local-reset failure](https://github.com/eliottcassidy2000/math/blob/93ac4285196515057c6ac9ae7774fb85027481de/research/cauchy-gilbreath-consecutive-prime-local-reset-fails-at-23857.md) is why that inherited reserve must be certified and not inferred from a freshly truncated prime packet. There is no infinite renewal claim.

```js
function make(k){
 let L=1;while(L<k)L*=2;
 const levels=[];let q=L,j=k;
 while(true){levels.push({q,j,v:new Int32Array(2*q)});if(j===0||j===q)break;let h=q>>1;if(j>h)j-=h;q=h;}
 let total=0;
 function leaf(z,i){return z.j===0?z.v[2*i]:Math.min(z.v[2*i],z.v[2*i+1]);}
 function add(i,bit){
  i%=L;let z=levels[0];if(levels.length===1){const old=leaf(z,i);z.v[2*i+(bit^1)]++;return total+=leaf(z,i)-old;}
  z.v[2*i+(bit^1)]++;
  for(let l=1;l<levels.length;l++){const parent=levels[l-1];z=levels[l];const h=z.q;i%=h;
   const a=parent.v[2*i],b=parent.v[2*i+1],c=parent.v[2*(i+h)],d=parent.v[2*(i+h)+1];
   const last=l===levels.length-1,old=last?leaf(z,i):0;
   if(parent.j<=h){z.v[2*i]=a+c;z.v[2*i+1]=b+d;}
   else{z.v[2*i]=Math.min(a+c,b+d);z.v[2*i+1]=Math.min(a+d,b+c);}
   if(last)total+=leaf(z,i)-old;
  }
  return total;
 }
 return add;
}
function horizon(p,H,G,K){
 let h=H,q=p,hs=[h];
 for(let j=0;j<K;j++){
  const add=make(j);let cost=0;
  while(h<q.length&&cost<G-1){cost=add(h,q[h]);h++;}
  if(cost<G-1)return {hs,failed:j};
  hs.push(h);
  let b=new Uint8Array(q.length),z=0;
  for(let i=1;i<q.length;i++){z^=q[i-1];b[i]=z;}q=b;
 }
 return {hs,failed:-1};
}
function checkSmall(){
 let seed=71983;const rand=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>28);
 const par=x=>{let s=0;for(;x;x&=x-1)s^=1;return s;};
 for(let j=0;j<=8;j++)for(let trial=0;trial<12;trial++){
  const start=rand(),v=Array.from({length:23},()=>rand()&1),add=make(j);
  for(let n=1;n<=v.length;n++){
   const got=add(start+n-1,v[n-1]);let best=Infinity;
   for(let phase=0;phase<1<<j;phase++){
    let score=0;
    for(let i=0;i<n;i++){let y=0;for(let m=0;m<j;m++)if((m&(start+i))===m)y^=(phase>>m)&1;score+=y^v[i];}
    best=Math.min(best,score);
   }
   if(got!==best)throw Error("incremental phase");
  }
 }
}
checkSmall();
const Q=1<<20,N=18000000,W=65536,H=146,G=77,K=128;
const s=new Uint8Array(N+1),P=new Int32Array(Q+1);
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
let n=0;for(let i=3;n<P.length&&i<=N;i+=2)if(!s[i])P[n++]=i;
if(P[Q]!==16290089)throw Error("sieve");
const sample=new Set([983011,733724,733725]);
for(let j=W;j<Q;j+=32768)sample.add(j);
const out=[];
for(const j of sample){
 let b=new Uint8Array(W);
 for(let i=0;i<W;i++)b[i]=((P[j+1-i]-P[j-i])/2)&1;
 for(let step=1;step<W;step*=2)for(let i=0;i<W;i++)if(i&step)b[i]^=b[i^step];
 out.push({p:P[j+1],...horizon(b,H,G,K)});
}
const max=[32,64,96,128].map(k=>Math.max(...out.map(a=>a.hs[k])));
const worst=out.reduce((a,b)=>a.hs[128]>b.hs[128]?a:b).p;
if(out.length!==33||out.some(t=>t.failed>=0)||max.join()!=="6542,14313,23247,32945"||worst!==1742579)throw Error("frontier");
```
