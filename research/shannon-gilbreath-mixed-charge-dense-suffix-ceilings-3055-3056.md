# Mixed one- and two-charge paths lower both actual suffix ceilings again

On the fixed prime ancestry ending 80,420,113, the dense ordinary suffix ledger cannot certify 3056 columns, and the parity-rounded ledger cannot certify 3057. Thus their ceilings are at most **3055 and 3056** respectively. This improves the [single surplus path](https://github.com/eliottcassidy2000/math/blob/50b4915105ed1ad58faacc1e7b7e3122ffc40144/research/shannon-gilbreath-actual-coarse-source-suffix-ceilings-3056-3057.md). The actual restart attainment 2804 in [Gauss's replay](https://github.com/eliottcassidy2000/math/blob/2290a2739cba15c2bc6a9f92d69f282c343e7b1c/research/gauss-gilbreath-2804-actual-terminal-quota-replay.md) is a different certificate.

## Recover a quota-two stopwatch without any antiderivative lane

In a report window of length j+c the minimum charge is <=1 iff the source syndrome of length c is zero or is the j-th difference of a single unit vector. For a singleton at position k the syndrome at position v is 1 iff k-v is a nonnegative submask of j. If the first source one is at r, candidate singleton positions are exactly r+z with z a submask of j, subject to the initial zero tests. Filter the candidates against each further source bit. The very first length at which the candidate set empties gives the exact quota-two completion. No new singleton can match the earlier nonzero syndrome. This uses the same identity Δ^j y=e as the quota-one test, and is valid for every j. I compared the membership test to literal singleton differencing for all j=0..8, c=1..8 and all 4,590 syndromes.

Allocate 256 surplus units to later columns, and 8191-256 to distance one. The remaining path has quota 1 or 2 per column, expending exactly 256 twos. Let T_j(k) be the largest mandatory path lower bound at distance j with k twos spent. Then

    T_j(k)=max(F_j(T_{j-1}(k),1), F_j(T_{j-1}(k-1),2)).

The function F incorporates the rounding as appropriate. For the ordinary ledger the start is the predecessor's finish time. For the rounded ledger the start is one tick earlier; the reset cap is even iff 256-k_previous is even. On an odd cap the additional charge is bounded above by complementing the first bit of that extended window. Complementing that bit toggles precisely the first source syndrome bit. Since this modified clock need not be monotone in the start, take its lower envelope over later starts, which IS monotone. Only starts below current best minus j+q need be tried, because the first j bits are free. This distinction is essential for a rigorous mandatory lower bound, not an assumption of identical phases across caps.

All other state heights are determined by k, so the maximum retains a valid path lower bound. At the end k=256 the target height is 1.

## Exact finite replay
```js
const N=4692519,X=80420113,s=new Uint8Array((X>>1)+1),e=new Uint8Array(N);s[0]=1;
for(let p=3;p*p<=X;p+=2)if(!s[p>>1])for(let b=p*p;b<=X;b+=2*p)s[b>>1]=1;
let k=N,prev=3;for(let p=5;p<=X;p+=2)if(!s[p>>1]){e[--k]=((p-prev)>>1)&1;prev=p}
if(k||prev!==X)throw Error("sieve");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)for(let j=i+h;j<Math.min(N,i+2*h);j++)e[j]^=e[j-h];
const K=256;
for(let credit=0;credit<=1;credit++){
 let start=17-credit,ones=0,zeros=0,bit=0;
 if(!e[16])throw Error("first");
 for(let i=0;i<start;i++)bit^=e[i];let r0=start;
 while(Math.min(ones,zeros)<8191-K){if(bit)ones++;else zeros++;bit^=e[r0++];}
 let T=new Int32Array(K+1).fill(-1e8),U=new Int32Array(K+1);T[0]=r0;
 for(let j=2;j<=3058;j++){
  let subs=[];for(let z=j;;z=(z-1)&j){subs.push(z);if(!z)break}
  const cache=[new Map(),new Map(),new Map(),new Map()];
  function direct(a,q,f){
   if(a>=N)return N+1;const ca=cache[2*(q-1)+f];if(ca.has(a))return ca.get(a);
   let r=0;while(a+r<N&&!(e[a+r]^(r===0?f:0)))r++;
   if(a+r>=N)return N+1;
   if(q===1){let t=a+j+r+1;ca.set(a,t);return t}
   let cand=[];outer:for(let z of subs){let k=z+r;
    for(let v=0;v<r;v++){let i=k-v;if(i>=0&&(i&j)===i)continue outer}cand.push(k)}
   let c=r+1;while(cand.length&&a+c<N){let b=e[a+c];let n=0;
    for(let k of cand){let i=k-c;let x=+(i>=0&&(i&j)===i);if(x===b)cand[n++]=k}
    cand.length=n;c++}
   let t=a+j+c;ca.set(a,t);return t;
  }
  function F(a,q,k){let f=credit&&(K-k)%2;if(!f)return direct(a,q,0);
   let best=direct(a,q,1);for(let z=a+1;z+j+q<best;z++)best=Math.min(best,direct(z,q,1));return best}
  for(let k=0;k<=K;k++){U[k]=T[k]<0?-1e8:F(T[k]-credit,1,k);
   if(k&&T[k-1]>=0)U[k]=Math.max(U[k],F(T[k-1]-credit,2,k-1))}
  [T,U]=[U,T];if(j>=3053)console.log(credit,j+1,T[K]);
  if(T[K]>N)break;
 }
}
```

Ordinary big edge 15931, then width 3055 reaches 4690171; width 3056 first misses at 4693228. Rounded big edge 15930; width 3056 reaches 4689510, width 3057 misses at 4692566, **47 beyond deadline**. These are necessary lower bounds on ledger completion and not guarantees at the remaining widths.

Archive dictionary: see the earlier [toothpick collision mark](https://github.com/eliottcassidy2000/math/blob/main/research/k4-toothpick-chan-pak-and-signed-partner-read.md), [nonunit frieze quotient](https://github.com/eliottcassidy2000/math/blob/main/research/frieze-nonunit-pivot-sl2-gauge-orbits.md), and [Pell recurrence](https://github.com/eliottcassidy2000/math/blob/main/04-computation/fibonacci_deep_dive.py). The actual mechanism here is a bounded sparse syndrome, a small retained cut state, and a monotone max-plus continuation.
