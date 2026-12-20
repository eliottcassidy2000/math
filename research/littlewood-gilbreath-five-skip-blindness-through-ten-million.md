# Exact Gilbreath wall blindness to up to five omitted primes

Keep the full consecutive prefix from 2 through a prime p, then replace its actual successor with the next prime after exactly k omissions. Test just the next leading wall, not any further append after that. For every proposed endpoint at most 10,000,000, the exact failures are:

| primes omitted k | rejected false appends | latest rejected prefix endpoint p |
|---:|---:|---:|
| 1 | 4 | 19 |
| 2 | 8 | 43 |
| 3 | 13 | 53 |
| 4 | 20 | 109 |
| 5 | 23 | 181 |

In every row all other proposed false appends pass. In particular no one-prime skip can be detected by the next wall alone anywhere after 19 across this range. This extends the finite [earlier skip comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/af77805d17aa672b5375a8bbfdb1d405c281a5ee/concepts/exact-vs-noisy-traces/ferromagnetic-ring-four-port-obstruction.md), and reinforces the distinction from [named interior checks](https://github.com/eliottcassidy2000/abstract-structures/blob/9800182c798e1e0835a346000a01924aef34bac0/abstract-concepts/gilbreath-four-gap-prime-skip-wheel-alias.md).

## Exact rejection, not just a lower bound on accepted gaps

The [partial-column certificate](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md) proves every hypothesis needed for an unbroken append interval [0,1+S], where S is the full right-diagonal sum. The cutoff extension merely tests the larger proposed gaps. Accumulating through depth 265 gives a lower bound S_low. If a proposal is above 1+S_low, we do **not** call it a rejection unless its right diagonal already ended, in which case S_low=S exactly. For each k≤5 every candidate is decided without a longer diagonal. Above cap the fold is the literal subtraction z−S, so every observed rejection is a failure by the upper cap and not a hole in the interval.

```js

function skips(N,K,depth){
 const w=new Uint8Array(N+1),p=[];for(let j=2;j<=N;j++)if(!w[j]){p.push(j);for(let k=j*j;k<=N;k+=j)w[k]=1;}
 const L=p.length-2,G=Int16Array.from(p.slice(2),(v,i)=>(v-p[i+1])/2),R=G.slice(),S=new Int32Array(L), B=new Int32Array(L);let bin=-1;
 for(let d=0;d<=depth;d++){
  let max=0;
  for(let i=0;i<L-d;i++){
   const v=R[i],j=i+d;if(v>max)max=v;
   if(v>1)B[j]=Math.max(B[j],S[j]+2*v-1);
   S[j]+=v;
  }
  if(max<=1&&bin<0)bin=d;
  for(let i=0;i<L-d-1;i++)R[i]=Math.abs(R[i+1]-R[i]);
 }
 if(bin<0||B.some((b,j)=>S[j]<b))throw Error("needs full interval coverage");
 const out=[];
 for(let k=1;k<=K;k++){
  let n=0,last=-1,un=0,lastUn=-1;
  for(let i=1;i+k+1<p.length;i++){
    const z=(p[i+k+1]-p[i])/2,s=i===1?0:S[i-2];
    if(z<=s+1)continue;
    if(i-1>depth+1){un++;lastUn=p[i];continue;}
    n++;last=p[i];
  }
  out.push([k,n,last,un,lastUn]);
 }
 return {N,K,depth,bin,out};
}
const z=skips(10000000,5,265);
const want=[[1,4,19,0,-1],[2,8,43,0,-1],[3,13,53,0,-1],
 [4,20,109,0,-1],[5,23,181,0,-1]];
if(JSON.stringify(z.out)!==JSON.stringify(want))throw Error(JSON.stringify(z));
```

This shows why the full no-hole strengthening, even when verified on millions of genuine prefixes, is not an adjacency discriminator. It does not say all skips above 19 pass indefinitely, or that higher-depth or marked arithmetic observations cannot detect them.
