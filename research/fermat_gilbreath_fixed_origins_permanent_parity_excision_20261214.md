# No fixed prime gap can keep supplying the positive Gilbreath half-gap wall

**Unconditional for actual consecutive primes.** For every finite collection of starting half-gaps, there is a finite prime prefix beyond which no positive cell on the normalized left wall has a larger-parent path ending at any of those gaps. A finite parity witness rules out all such origins for *every* continuation thereafter, even nonprime continuations. There is no claim that the wall is binary or that all large or moving origins are excluded.

This uses the [ordered path budget](https://github.com/eliottcassidy2000/math/blob/21a89b44234d7a7cfd6bbd9c045760f2930643d5/research/weil_gilbreath_saturated_spine_distance_and_rib_bypass_20261214.md), [endpoint-aware stacked cuts](https://github.com/eliottcassidy2000/math/blob/a237768c965ba08f06ea42bbdb0635c8d6bb36f6/research/fermat_gilbreath_nested_rib_endpoint_budget_20261214.md), and [the residue-only obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e6308f314d136a394895f81aa3a825941e328a3b/abstract-concepts/gilbreath-residue-only-origin-popcount-obstruction.md). The new move is to keep the single skipped-sibling parity on each right-removal rail, not the residue class of an isolated run. These are different relaxations.

## A one-sided running certificate

Index odd primes from p_0=3. Set g_j=(p_(j+1)-p_j)/2; write h(a,b) for the nonnegative absolute-difference cell on [a,b], and q(a,b)=h(a,b) mod 2. On a backward larger-parent step the increase in the tracked height is exactly the skipped sibling height. When a step removes the rightmost site b from [a,b], it skips [a+1,b] and so pays at least q(a+1,b).

Suppose we want to eliminate all origins j<=J. A path from [0,n] to such a singleton must remove every right endpoint b=n,n-1,...,J+1, with left endpoint in [0,J]. Ignore *all* charges for removing a left endpoint, even if those charges are enormous. For each a<=J initialize and update

    V_J(a) = max_{a<=j<=J} g_j
    V_b(a) = max_{a<=c<=J} (V_(b-1)(c) - q(c+1,b)),   b>J.

Reason: at right level b, the path may first increment the left endpoint freely from a to some c, then remove b, incurring the indicated parity. Below b=J all charges can also be ignored, but the eventual origin must be >=a. Thus if an actual larger-parent path from [0,n] ends at j<=J, then h(0,n)<=V_n(0). The upper bound V_b(a) decreases weakly in b: the vector at each step is nonincreasing across a by construction, and all charges are nonnegative. A witness V_b(0)<=0 therefore removes every old origin for all later positive wall cells. A witness V_b(0)<=1 suffices for excluding any wall value >=2 explained by an origin <=J. Future half-gaps cannot invalidate either certificate, since all previously paid parity cells are fixed by supplied input. Negative residual scores must be kept, not reflected or replaced by other gap origins. The suffix-max recurrence takes O(J+1) per right endpoint.

## Why the cut must eventually close

For every fixed m, the sequence q(m,b) as b increases has infinitely many ones. Indeed, q(m,m+t) is the lower Pascal transform mod 2 of the gap parity tape starting at m. The transform is its own inverse: in the composite, the interval [i,t] contributes the binomial convolution coefficient C(t,i)2^(t-i), which vanishes mod 2 off the diagonal. If q(m,m+t) had finite support, its inverse would be a finite sum of binomial coordinates t -> C(t,k) mod 2; by Lucas each is periodic with period a sufficiently large power of two, simultaneously for all used k. Thus the actual prime half-gap parity would be eventually periodic. Integrating those gaps modulo 2 would then give eventual periodicity of the odd-prime mod-4 classes (a doubled period always suffices). This contradicts [Shiu's strings of congruent consecutive primes](https://doi.org/10.1112/S0024610799007863): the two classes modulo 4 each have arbitrarily long constant runs, so no eventual period can accommodate both.

Now V_b(J) tends to minus infinity because every new 1 on its right-removal rail costs 1. Induct downwards. If V_b(a) did not tend to minus infinity, its integer monotone values would stabilize. By induction, eventually every c>a term in the recurrence is below that putative stable value. The c=a term would then have to preserve the value for all future b, impossible because q(a+1,b)=1 infinitely often. This proves escape for every finite J, without an independence assumption about the rails, a prime gap upper bound, or a choice of which rib the wall will cross.

The same proof works for left-root positions other than 0 or for any non-eventually-periodic parity tape. Aperiodicity alone gives no uniform escape time: start with (H,1,1,...) for as long as desired with H>=3, then append a non-eventually-periodic positive tape. Throughout the constant tail of that prefix the left cell remains H−1 and its origin stays at index 0. In particular the theorem about actual primes does not by itself prove a linear lower bound on the origin index or any global height bound.

## Exact certificates on consecutive primes

Indices J are zero-based; the last relevant prime p_(b+1) corresponds to b+1 half-gaps. Each last column is a permanent exclusion, not a longest origin lifetime measured by sampling future values.

| First J+1 gaps | Max of initial gaps | First prime certifying residual <=1 | First prime certifying residual <=0 |
|---:|---:|---:|---:|
| 16 | 3 | 197 | 211 |
| 64 | 7 | 1061 | 1093 |
| 256 | 17 | 5021 | 5077 |
| 1024 | 17 | 20809 | 21001 |
| 4096 | 36 | 93089 | 93251 |

An initial exploratory exact-integer frontier tracked the actual larger-parent origin around each seed's radius-16 box. It cut the naive depth-16 maximum on 154 of the 40,000 previous prefixes, but did not beat the naive depth-32 maximum on any of those prefixes. That makes the permanent origin exclusion more useful than just another finite cap comparison. The remaining issue for Gilbreath is to control the receding family of new origins at heights >=2; fixed-prefix exclusion leaves that moving band untouched.

### JavaScript replay

```js
function replay(Js=[15,63,255,1023,4095],N=16384,limit=200000) {
const P=new Uint8Array(limit+1),p=[];
for(let x=2;x*x<=limit;x++)if(!P[x])for(let y=x*x;y<=limit;y+=x)P[y]=1;
for(let x=3;x<=limit&&p.length<=N;x+=2)if(!P[x])p.push(x);
if(p.length!==N+1)throw "increase sieve";
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const q=new Uint8Array(N),pow=2**Math.ceil(Math.log2(N));for(let j=0;j<N;j++)q[j]=g[j]&1;
for(let bit=1;bit<pow;bit*=2)for(let j=0;j<N;j++)if(j&bit)q[j]^=q[j^bit];
const checks=[];
for(const J of Js){
const bits=Array.from({length:J+1},()=>new Uint8Array(Math.ceil(N/8)));
const z=q.slice();for(let a=0;a<=J;a++){for(let b=N-1;b>=a+1;b--)z[b]^=z[b-1];for(let b=J+1;b<N;b++)if(z[b])bits[a][b>>3]|=1<<(b&7);}
const v=new Int32Array(J+1);let s=0;for(let a=J;a>=0;a--)v[a]=s=Math.max(s,g[a]);
const gMax=v[0];let at1=v[0]<=1?J:null,at0=v[0]<=0?J:null;
for(let b=J+1;b<N&&at0===null;b++){
const pos=b>>3,bit=b&7;let next=-2147483648;
for(let a=J;a>=0;a--)v[a]=next=Math.max(next,v[a]-((bits[a][pos]>>bit)&1));
if(v[0]<=1&&at1===null)at1=b;if(v[0]<=0)at0=b;
}
checks.push({J,gMax,at1,p1:at1===null?null:p[at1+1],at0,p0:at0===null?null:p[at0+1]});
}return checks;
}
console.log(replay());
```

The prefix parity register starts with q(0,b), obtained by a subset XOR transform on g mod 2. The loop for rail a then applies one backward XOR in b to get q(a+1,b) from q(a,b). This is Pascal's recurrence, at indices b>=a+1, with the update run in descending order so it cannot overwrite a needed bit. The prefix is longer than the last certificate only to provide the fixed search range.

## Sharpening: charge both sides from a real integer seed frontier

Related independent result: [Hadamard's all-budgets expiration by a zero-sibling ray](https://github.com/eliottcassidy2000/math/blob/8b9fa5aa4d1c6bc75cdd96eef3f1e0b5f99c75b7/research/gilbreath_prime_origins_all_finite_budgets_expire_20261214.md). The recurrence below is a finite-witness route which preserves the ordered left address; unlike the compactness argument it gives the numerical certificate for a full initial block. [Cauchy's observed terminal arm](https://github.com/eliottcassidy2000/math/blob/deed8da8fa3749c5ccc99f135d5a49d6a13c9785/research/gilbreath_sparse_hot_provenance_forest_20261214.md) illustrates why the moving-origin issue survives.

Every old-origin path crosses the frontier b=J at some a<=J; initialize W_J(a)=h(a,J), using the actual integer array there rather than max g. For b>J also charge left removals at least q(a,b-1):

    W_b(a) = max(W_(b-1)(a) - q(a+1,b), W_b(a+1) - q(a,b-1)).

Compute in decreasing order of a, with W_b(J+1)=-infinity. The number max_a W_b(a) is nonincreasing in b: on every path to the seed frontier, the crossing from b to b-1 costs a nonnegative amount. Unlike V, individual W entries need not be monotone. This gives earlier permanent cutoffs:

| First J+1 gaps | First ending prime certifying <=1 | First ending prime certifying <=0 |
|---:|---:|---:|
| 16 | 71 | 149 |
| 64 | 811 | 829 |
| 256 | 1657 | 3659 |
| 1024 | 8209 | 17581 |
| 4096 | 39047 | 84719 |

Independent direct integer replay through the first 16,384 prefixes finds the last positive wall origin among the first 4,096 gaps at ending prime 84,673, only five prime-index increments before the permanent zero certificate at 84,719. Only the finite upper certificates, not the last-seen census alone, permit excluding arbitrary later continuations.

### Both-sided replay

```js
function replay(Js=[15,63,255,1023,4095],N=16384,limit=200000) {
const P=new Uint8Array(limit+1),p=[];
for(let x=2;x*x<=limit;x++)if(!P[x])for(let y=x*x;y<=limit;y+=x)P[y]=1;
for(let x=3;x<=limit&&p.length<=N;x+=2)if(!P[x])p.push(x);
if(p.length!==N+1)throw "increase sieve";
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const q=new Uint8Array(N),pow=2**Math.ceil(Math.log2(N));for(let j=0;j<N;j++)q[j]=g[j]&1;
for(let bit=1;bit<pow;bit*=2)for(let j=0;j<N;j++)if(j&bit)q[j]^=q[j^bit];
const checks=[];
for(const J of Js){
const bits=Array.from({length:J+1},()=>new Uint8Array(Math.ceil(N/8)));
const z=q.slice();for(let a=0;a<=J;a++){for(let b=N-1;b>=a+1;b--)z[b]^=z[b-1];for(let b=J;b<N;b++)if(z[b])bits[a][b>>3]|=1<<(b&7);}
const v=new Int32Array(J+1), edge=g.slice(0,J+1);let s=0;for(let d=0;d<=J;d++){v[J-d]=edge[J-d];s=Math.max(s,v[J-d]);for(let a=0;a<J-d;a++)edge[a]=Math.abs(edge[a+1]-edge[a]);}
const gMax=s;let at1=s<=1?J:null,at0=s<=0?J:null;
for(let b=J+1;b<N&&at0===null;b++){
const pos=b>>3,bit=b&7,old=(b-1)>>3,ob=(b-1)&7;let max=-2147483648;
for(let a=J;a>=0;a--){const skip=(a===0?q[b-1]:((bits[a-1][old]>>ob)&1));const left=(a<J?v[a+1]-skip:-2147483648);v[a]=Math.max(left,v[a]-((bits[a][pos]>>bit)&1));max=Math.max(max,v[a]);}
if(max<=1&&at1===null)at1=b;if(max<=0)at0=b;
}
checks.push({J,gMax,at1,p1:at1===null?null:p[at1+1],at0,p0:at0===null?null:p[at0+1]});
}return checks;
}
console.log(replay());
```
