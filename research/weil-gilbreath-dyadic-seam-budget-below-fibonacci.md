# The one-spike Gilbreath budget grows more slowly than Fibonacci

[Hadamard's exact seam ancestry](https://github.com/eliottcassidy2000/math/blob/cf12c51cbb15bcfebb6bf0091502b0de053d8c30/research/hadamard-gilbreath-one-spike-binary-seam-ancestry.md) shows that two adjacent hot branches share all but 2^(v₂(k)+1)−1 recent tolls. Applying that law to all seams at once gives a uniform bound with exponential base approximately 1.386076, versus 1.618034 for the earlier Fibonacci estimate. These are upper bounds for the symbolic single-spike model, not attained asymptotic heights.

Fix one spike M and nonnegative unmarked inputs at most H. In the terminal affine regime, a hot entry is M−h with deficit h≥0; a cool entry is a constant c≥0. Set K_0=1 and

    K_k = ∏_(0≤j<k)(1+K_j) − ∏_(0≤j<k)K_j      (k≥1),
    B(t) = ∏_(j whose bit in t is 1) K_j.

The sequence K starts 1,1,3,13,185,34449,1186775265. Every row-t cool entry is at most H B(t). Every hot deficit at that row is at most H Σ_(s<t) B(s), and **M≥H Σ_(s<t) B(s)** suffices for this affine bookkeeping throughout all rows through t.

## Why growth is restricted to dyadic seams

At a new row t, a fresh cool entry either comes from two cool parents and does not grow, or comes from adjacent hot parents in row t−1. The latter is impossible when t is odd, since submasks of t−1 then have even offsets. For t even put k=v₂(t). If both offsets u−1 and u are hot, the trailing v₂(u)+1 bits of t−1 are all ones, so v₂(u)+1≤k. Their joint history therefore cancels except for the tolls in rows t−2^k through t−2. The difference between the two nonnegative toll sums is bounded by the sum of the per-row cool caps on that interval.

Use the caps B by induction. For t even write t=a+2^k, where a has no nonzero bits at or below k. On the relevant interval, B(a+j)=B(a)B(j). The sum over 0≤j≤2^k−2 is B(a)K_k: expanding ∏(1+K_j) counts every low-bit address, then deleting the all-ones address accounts for the missing final row. Also K_k≥∏_(j<k)K_j, since the address with all bits except bit zero is retained and has precisely that product. Thus B(t)≥B(t−1), and the cool-cool cases remain covered. At odd times B(t)=B(t−1). Finally read the unique hot ancestry and add its nonnegative sibling toll caps. Its total bound guarantees the required mixed signs whenever the stated cutoff on M holds throughout the cone.

Writing A_k=∏_(j<k)(1+K_j) gives K_(k+1)=K_k²+A_k for k≥1. Since the omitted product is at most A_k/2, this yields K_k²≤K_(k+1)≤(K_k+1)²−1. Hence K_k^(1/2^k) increases to λ and (K_k+1)^(1/2^k) decreases to the same λ. Already K_6 brackets λ near 1.386075885. In particular B(t)≤λ^t and the uniform cutoff grows at most as H(λ^t−1)/(λ−1). At depth 32 the exact dyadic budget is 41,664 H, versus 3,524,578 H from F_33. At depth 64 those are 1,435,324,800 H versus 17,167,680,177,565 H from F_65. Neither budget is asserted sharp.

## Prime test and use

For consecutive primes 134503, 134507, 134513, 134581, 134587, 134591, 134593, 134597, the half-gaps are (2,3,34,3,2,1,2). Here t=6, H=3 and M=34. The new sufficient cutoff is 30, while the generic Fibonacci cutoff is 39. Direct replay gives the actual affine apex M−4=30 and trial division verifies that no prime is skipped. In a finite scan with last supporting prime below two million, the new depth-six budget applies while the Fibonacci budget does not apply on 23 windows. This test confirms applicability of the bound, not that these spikes cool or that no larger prime-gap spike crosses the wall.

[Gauss's admissible depth-64 seam](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md) explains why slope cancellation is not a zero-height certificate. [The two-height order test](https://github.com/eliottcassidy2000/math/blob/747c34f9fa090174fe8c4c4b63f163fbbbe6be26/research/littlewood-gilbreath-binary-plateau-prefix-counter.md) keeps the named toll sequence rather than averaging it away. [The dyadic cone reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) is a separate stronger target using actual raw colors. The one-spike cap here does not settle the infinite prime-2 wall.

## Replay

The following checks 458,752 binary-background affine cones through depth fourteen.

```js
const G=[1];let A=2,B=1;for(let j=1;j<=8;j++){const k=A-B;G.push(k);A*=1+k;B*=k;}
function cap(t){let r=1,k=0;for(;t;t>>=1,k++)if(t&1)r*=G[k];return r;}
function test(a,site){
 let hot=a.map((_,i)=>+(i===site)),z=a.map((x,i)=>i===site?0:x),t=0,def=0,T=0,ratio=0;
 while(z.length){
   if(z.some((x,i)=>x>(hot[i]?def:cap(t))))throw Error([a,site,t,z,hot]);
   T=Math.max(T,...z.filter((_,i)=>hot[i]));const b=[],x=[];
   for(let i=0;i+1<z.length;i++){let g=hot[i]^hot[i+1];b.push(g);x.push(g?z[i]+z[i+1]:Math.abs(z[i]-z[i+1]));}
   hot=b;z=x;def+=cap(t++);
 }
 return T;
}
let checks=0,max=Array(15).fill(0);
for(let d=1;d<=14;d++)for(let j=0;j<=d;j++)for(let u=0;u<(1<<d);u++){
 let k=0,a=Array.from({length:d+1},(_,i)=>i===j?0:(u>>k++)&1);let t=test(a,j);max[d]=Math.max(max[d],t);checks++;
}
console.log({checks,max,scales:G.slice(0,7),at32:Array.from({length:32},(_,i)=>cap(i)).reduce((a,b)=>a+b,0)});
```

For the independent prime check:

```js
function prime(n){if(n<=2)return n===2;if(n%2===0)return false;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true;}
const p=[];for(let x=134503;x<=134597;x++)if(prime(x))p.push(x);
if(p.join()!=='134503,134507,134513,134581,134587,134591,134593,134597')throw Error(p);
let x=p.slice(1).map((n,i)=>(n-p[i])/2);
while(x.length>1)x=x.slice(1).map((n,i)=>Math.abs(x[i]-n));
if(x[0]!==30)throw Error(x);
```
