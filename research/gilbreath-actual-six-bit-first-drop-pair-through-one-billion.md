# First actual six-bit first-drop pair in the billion-prime-value census

The [span-limited billion census](https://github.com/eliottcassidy2000/math/blob/8cb18ce905f60e695e7dc3e54653c0f82112f13e/research/gilbreath-actual-first-drop-span-billion-156-and-15610.md) excludes six bits below physical span one million. Removing the span cap produces a six-bit pair: **the exact minimum through final prime 10^9 is 70,861,976**, and there is no seven-bit pair through the same prime-value bound at any span.

| | Six consecutive primes | Half-gap row | Left edge |
|---|---|---|---|
| Earlier | 173521277, 173521279, 173521289, 173521423, 173521427, 173521441 | (1,5,67,2,7) | (1,4,58,55,2) |
| Later | 244383089, 244383091, 244383101, 244383107, 244383239, 244383253 | (1,5,3,66,7) | (1,4,2,59,2) |

The two first strict drops are at depths 3 and 2, both positive. The full valuation profiles match and the middle transfer is exactly 64. Direct trial division separately verifies all twelve listed primes and the absence of extra primes *inside either marked window*. A separate interval sieve finds 3,699,474 intermediate primes strictly between the windows. Collapsing those sites is fine when reporting the span, but destroys the consecutive-prime tape. None of this gives a later cutoff or reaches the leading wall.

## Exact replay with no span cap

If the common sum of the two middle half-gaps is M, the transfer cannot exceed M−2 because both coordinates are positive. For six bits the census may therefore omit all rows with M<66. The retained count 68,443 is the number of windows passing that cutoff plus a positive first drop at depth 2–4, before checking whether another window has its signature. To test s, keep the latest start for each signature and each drop depth. For any later endpoint this yields the best possible earlier start with the desired differing depth. No entry expires. Since any higher-precision pair would also preserve seven bits, absence at seven proves all higher exclusions.

```js
function scan(N){
 const block=1<<20,root=Math.floor(Math.sqrt(N)),ps=[];
 for(let p=3;p<=root;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
 function* primes(){for(let z=3;z<=N;z+=2*block){
  const m=Math.min(block,1+Math.floor((N-z)/2)),A=new Uint8Array(m), hi=z+2*(m-1);
  for(const p of ps){if(p*p>hi)break;let x=Math.max(p*p,Math.ceil(z/p)*p);if(x%2===0)x+=p;for(let i=(x-z)/2;i<m;i+=p)A[i]=1;}
  for(let i=0;i<m;i++)if(!A[i])yield z+2*i;
 }}

 let P=[], maps=Array.from({length:5},()=>new Map()),best=Array(5).fill(null),near=0;
 const val=n=>n===0?99:31-Math.clz32(n&-n);
 function tri(A){let vals=[],left=[],d=0;while(A.length){if(left.length&&!d&&A[0]<left.at(-1))d=left.length;left.push(A[0]);vals.push(...A.map(val));A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}return {vals:vals.join(),left,d};}
 for(const p of primes()){
  P.push(p);if(P.length<6)continue;
  const W=P.slice(1).map((x,i)=>(x-P[i])/2);if(W[1]<2*W[0]||W[2]+W[3]<66){P.shift();continue;}const T=tri(W),u=P[0];
  if(T.d>=2&&T.left[T.d]>0){
   near++;
   const key=[W[0],W[1],W[4],p-u,T.vals].join(":");
   for(let s=6;s<=10&&2**s<=W[2]+W[3]-2;s++){
    const k=key+":"+W[2]%(2**s),M=maps[s-6],entry=M.get(k)??[];
    for(let d=2;d<=4;d++)if(d!==T.d&&entry[d]&&(!best[s-6]||p-entry[d][0]<best[s-6].span)){
     const Q=entry[d]; best[s-6]={p0:Q[0],p1:u,span:p-Q[0],first:Q.slice(1).map((x,i)=>(x-Q[i])/2),second:W,depths:[d,T.d]};
    }
    entry[T.d]=P.slice();M.set(k,entry);
   }
  }
  P.shift();
 }return {N,near,best};}
const R=scan(1000000000), w=R.best[0];
if(R.near!==68443 || w.span!==70861976 || w.p0!==173521277 || w.p1!==244383089 || R.best.slice(1).some(Boolean))throw Error("census");
```
