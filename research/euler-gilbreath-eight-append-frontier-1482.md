# Adaptive Pascal windows extend the eight-append certificate back to prefix 1482

[Shannon's full million-prefix sweep](https://github.com/eliottcassidy2000/math/blob/426efc7d3a684a80de9f1c532265ee819255ad7a/research/shannon-gilbreath-million-prefix-81-power-eight-rectangles.md) starts at prefix 2208 because it uses predetermined windows. Greedy windows selected from the old parity edge close the next **726** prefixes, extending the consecutive interval to **every prefix 1482 through 1,048,576**. The new first prefix ends at prime 12,433. Every such fixed old actual prefix admits all ordered eight-appends with each appended half-gap in 1 through 81. This does not address the infinite prime-side recharge.

For each prefix, measure the actual first permanently binary depth of its right edge. All old heights are at most 81. Starting at this depth, greedily grant each future layer the shortest interval in which *every* homogeneous Pascal phase has at least 80 ones. This cools the next layer regardless of the incoming gap. Use the zero-entry integral of the old parity edge as representative. After k layers the possible words differ by XOR of any subset of the k periodic Pascal columns binom(i,r) modulo 2, r<k. Directly enumerate these phases (at most 128); the old exact magnitudes are only used to locate the initial binary depth and bound the heights. Monotonicity of the minimum as an interval extends proves the greedy earliest endpoint is safe and leaves the largest suffix. Prefix 1481 still fails this particular test at 81 (it passes at 79); this is not a counterexample to an eight-append rectangle there.

```js
const Q=2207,N=24000,s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
if(p[1482]!==12433||p[Q]!==19471)throw Error("sieve");
const phase=[];
for(let k=0;k<8;k++){
 const L=1<<Math.ceil(Math.log2(k||1));
 phase[k]=Array.from({length:L},(_,i)=>Array.from({length:1<<k},(_,x)=>{
  let q=i,b=0;for(;;){if(q<k)b^=x>>>q&1;if(!q)return b;q=(q-1)&i;}
 }));
}
const d=[];
for(let n=1;n<=Q;n++){
 let x=(p[n]-p[n-1])/2;
 for(let i=0;i<n;i++){const y=d[i]??0;d[i]=x;x=Math.abs(x-y);}
 if(n<1481)continue;
 if(d.some(x=>x>81)||d.at(-1)>1)throw Error("initial bound");
 let b=d.findLastIndex(x=>x>1)+1,A=d.map(x=>x&1),passed=true;
 for(let k=0;k<8;k++){
  const F=phase[k],P=new Int16Array(F[0].length);
  for(;b<n;){const v=F[b%F.length],a=A[b++];let m=32767;
   for(let j=0;j<P.length;j++){P[j]+=a^v[j];m=Math.min(m,P[j]);}
   if(m>=80)break;
  }
  if(P.some(x=>x<80)){passed=false;break;}
  let t=0;A=A.map(x=>{const y=t;t^=x;return y;});
 }
 if(passed!==(n>=1482))throw Error("frontier "+n);
}
```
The shorter-prefix proof uses the same right-edge Pascal fiber and a different resource allocation, not a second observation of the prime tape at every hypothetical step.
