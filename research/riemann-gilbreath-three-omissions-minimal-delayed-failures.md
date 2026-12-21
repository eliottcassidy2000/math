# Three omissions can fail even when every proper subset is safe

This extends the [one-omission panel](./riemann-gilbreath-single-omission-16-step-replay.md) and [Weil's delayed two-omission witness](./weil-gilbreath-two-omissions-delayed-failure-53.md). At each of 1,024 actual prefixes starting at prime 3, omit the first future prime and two among future ranks 2..11, then append the remaining actual primes through rank 12. Of 46,080 tapes, 239 fail somewhere; exactly **eight** fail while every proper subset of the same three omissions stays binary through rank 12.

Two of those eight are delayed past the first append after the last omission:
* Start at 17, omit 19,29,37. First failure at 43, bottom 2. The bottom table at 43 in binary subset order is (0,1,1,1,1,0,0,2); the third mixed difference is 4.
* Start at 23, omit 29,37,59. First failure at 67, bottom 2. The corresponding table is (0,0,0,0,0,1,1,2); the third mixed difference is **zero**.

Thus minimality of the bad omission set is not the same as nonvanishing of its top mixed difference. In both delayed cases the parity of that mixed difference misses the failure, and in the second even the full integer mixed difference misses minimality. These tapes skip primes, so neither is a counterexample to Gilbreath.

Replay:
```js
const Q=1024,H=12,W=160,N=12000,z=new Uint8Array(N),P=[];
for(let i=2;i*i<N;i++)if(!z[i])for(let j=i*i;j<N;j+=i)z[j]=1;
for(let i=3;P.length<Q+H+1;i+=2)if(!z[i])P.push(i);
const a=new Uint8Array(W),b=new Uint8Array(W),hits=[];
function put(e,l,x){
 let d=0;
 for(let k=0;k<Math.min(W,l+1);k++){
  let q=e[k];e[k]=x;if(x>1)d=k+1;x=Math.abs(x-q);
 }
 if(d===W)throw Error("uncertified");
 return l<W?e[l]:0;
}
let count=0,failed=0;
for(let n=0;n<Q;n++){
 if(n)put(a,n-1,(P[n]-P[n-1])/2);
 const memo=new Map;
 function fold(M){
  if(memo.has(M))return memo.get(M);
  b.set(a);let prev=P[n],l=n;
  for(let t=0;t<H;t++)if(!(M>>t&1)){
   let p=P[n+1+t],v=put(b,l++,(p-prev)/2);prev=p;
   if(v>1){const ans=[t,p,v];memo.set(M,ans);return ans;}
  }
  memo.set(M,null);return null;
 }
 for(let j=1;j<H-2;j++)for(let k=j+1;k<H-1;k++){
  const x=1<<j,y=1<<k,M=1|x|y;count++;
  const first=fold(M);if(!first)continue;failed++;
  if([0,1,x,y,1|x,1|y,x|y].some(fold))continue;
  hits.push([P[n],P[n+1],P[n+1+j],P[n+1+k],first[1],first[2],first[0]-k-1]);
 }
}
if(count!==46080||failed!==239||hits.length!==8||hits.filter(x=>x[6]>0).length!==2)throw Error("census");
console.log(hits);
```
The truncation is exact when it applies: the old tail is binary by induction and the last inspected height is binary, so the rest of the fold remains binary. The eight-entry witness tables can also be checked with ordinary full absolute differences from prime 3.
