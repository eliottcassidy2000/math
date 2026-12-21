# Four single-omission failures in a 16-step panel

Following [the startup span slack examples](./lagrange-gilbreath-eight-append-sharp-wheel-span-slack.md), use the actual old prefix from prime 3, skip exactly the next actual prime, then append the following 16 actual primes. The old prefix ranges over 16,384 consecutive endpoints starting at 3. Exactly four prefixes have a bottom above one anywhere in the next 16 steps. They omit 5, 7, 11 or 23 respectively, and all four already fail at the first append, with bottom 2. Every other tested omission keeps all sixteen bottoms binary. Skipping at a later step of a block of actual appends is equivalent to starting the test at the endpoint immediately before the omission.

The replay below retains 384 edge cells. Each success is exact: before the truncation applies the bottom is directly read; afterward, the old tail is certified binary by induction, and if the last retained output is binary, folding over the rest of that tail cannot leave {0,1}. There are no undecided cases and the largest inspected last nonbinary depth plus one is 79. This does not assert safety for arbitrary omissions, more future steps, or all primes.
```js
const N=250000,Q=16384,W=384,H=16,z=new Uint8Array(N),P=[];
for(let i=2;i*i<N;i++)if(!z[i])for(let j=i*i;j<N;j+=i)z[j]=1;
for(let i=3;P.length<Q+H+2;i+=2)if(!z[i])P.push(i);
const a=new Uint8Array(W),b=new Uint8Array(W),hits=[];
let max=0;
function put(e,l,x){
 let d=0;
 for(let k=0;k<Math.min(W,l+1);k++){
  const q=e[k];e[k]=x;
  if(x>1)d=k+1;
  x=Math.abs(x-q);
 }
 return d;
}
for(let n=0;n<Q;n++){
 if(n&&put(a,n-1,(P[n]-P[n-1])/2)===W)throw Error("uncertified actual tail");
 b.set(a);let prev=P[n];
 for(let t=1;t<=H;t++){
  const now=P[n+t+1],d=put(b,n+t-1,(now-prev)/2);
  max=Math.max(max,d);prev=now;
  if(n+t<=W&&b[n+t-1]>1){hits.push([P[n],P[n+1],now,t,b[n+t-1]]);break;}
  if(d===W)throw Error("uncertified hypothetical tail");
 }
}
console.log({hits,max});
// [[3,5,7,1,2],[5,7,11,1,2],[7,11,13,1,2],[19,23,29,1,2]], max=79
```
