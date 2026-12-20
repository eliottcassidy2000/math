# Matching growing-order marginals does not determine the dyadic plateau

[Gauss's fixed-occupancy Gaussian crossover](https://github.com/eliottcassidy2000/math/blob/d7db99e86f2fd220c42ad71307e324aa730c8162/research/gauss-gilbreath-dyadic-two-counter-gaussian-crossover.md) gives a typical right live fraction 1/4 at square-root occupancy for the uniform model. There are deterministic left banks that each have this occupancy, with **exactly the same joint coordinate histograms through order r**, but whose right fractions approach 0 and 1 respectively. Here r may grow like c·m/log₂ m for any fixed c<1.

Let m=2k, N=2^m and K=2^k. Partition the coordinates into k pairs. The common bank starts with all K masks choosing exactly one bit of each pair. Its right transform has exactly K ones: a right subset using both bits of a pair is not covered; one missing a pair is covered an even number of times; one choosing exactly one of each has a single cover. Delete any 2^r masks from the common bank, where 1≤r≤k−1. This changes at most 2^r K right sites, since each removed mask has weight k.

Partition the k pairs into r+1 groups of sizes differing by at most one. The trade corners are the masks in which every bit of a group is simultaneously 0 or 1. To one bank add the 2^r corners with an odd number of zero groups; to the other add those with an even number. Corners are disjoint from the common bank, since they use zero or two bits of a pair. Both final occupancies are exactly K. For any projection onto at most r coordinates, some group is invisible. Toggling that group pairs the odd and even corners without changing any observed coordinate. Thus all named marginals through order r agree exactly, not just their expectations.

## One corner decides the global count

A right point misses a group when it selects none of its coordinates. If it misses h groups, those are the only groups whose bits can be zero in a covering corner. When h≥1, exactly 2^(h−1) of those corners are even and the same number odd. Thus the odd bank’s trade contributes 1 iff h=1, and the even bank’s trade contributes 1 iff h=0 or 1. Equivalently the difference of their right registers is exactly the mask of points meeting **every** group. The exact fraction of that mask is ∏_g (1−2^(−|g|)), by disjointness of the groups.

Only the common bank and the exceptional missed-group points need be charged to both bounds. By the union bound,

    ε = (1+2^r)·2^(−k) + (r+1)·2^(−2 floor(k/(r+1))),
    R_odd / N ≤ ε,      R_even / N ≥ 1−ε.

For r=floor(c·m/log₂ m) with c<1, both terms tend to zero. The second is O(m^(1−1/c)/log m), with a bounded factor from rounding. This is a uniform failure of a growing-order local test, not a counterexample to Gauss's result for uniformly sampled left banks. Also these two banks differ in only 2^(r+1) of N membership bits, and their exact right disagreement is independent of the common bank. For trade groups of a common size b, the disagreement fraction is (1−2^(−b))^(r+1), giving its own crossover to exp(−λ) when (r+1)2^(−b) tends to λ. That is a missing-group crossover rather than Gauss’s Hamming cutoff.

The trade uses the Rule 90 Boolean cube as a downset transform, a marked Ferrers face partition for the common bank, and the tournament atlas's distinction between a fixed projection and the full glued read. The corresponding question for prime windows is whether prime adjacency or an absolute magnitude screen excludes the live corner *in the same frame*, rather than whether the conditioned histogram looks Gaussian. None of these banks is asserted to be realized on consecutive primes.

## Exact replay

2,249 joint projection comparisons. At m=16 and r=2 the banks have occupancy 256 and identical one- and two-coordinate histograms; their respective right counts are 6,235 and 64,890 of 65,536.

```js
console.log((()=>{let tests=0,table=[];function run(k,r){let m=2*k,N=2**m,K=2**k,S=Array.from({length:K},(_,x)=>Array.from({length:k},(_,i)=>1<<(2*i+((x>>i)&1))).reduce((a,b)=>a|b,0)),B=Array(r+1).fill(0);for(let i=0;i<k;i++)B[i%(r+1)]|=3<<(2*i);let D=S.slice(2**r),A=D.slice(),E=D.slice();for(let t=0;t<2**(r+1);t++){let a=N-1,b=0;for(let i=0;i<=r;i++)if(t>>i&1){a^=B[i];b^=1}(b?A:E).push(a)}
function count(X){let b=new Uint8Array(N);for(let j of X)b[j]^=1;for(let d=1;d<N;d*=2)for(let j=0;j<N;j+=2*d)for(let z=j;z<j+d;z++)b[z]^=b[z+d];return b.reduce((s,x)=>s+x,0)}
for(let q=0;q<N;q++){let t=q,n=0;while(t){t&=t-1;n++}if(n>r)continue;let b=new Map();for(const x of A)b.set(x&q,(b.get(x&q)??0)+1);for(const x of E)b.set(x&q,(b.get(x&q)??0)-1);if([...b.values()].some(y=>y))throw Error("marginal");tests++;}
const x=count(A),y=count(E),h=(1+2**r)*K+(r+1)*N/2**(2*Math.floor(k/(r+1)));if(A.length!==K||E.length!==K||x>h||N-y>h)throw Error("bound");return [k,r,x,y,N];
}for(let k=2;k<=8;k++)for(let r=1;r<=Math.min(k-1,3);r++)table.push(run(k,r));return {tests,table};})());
```
