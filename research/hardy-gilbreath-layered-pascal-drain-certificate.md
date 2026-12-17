# The rooted Gilbreath drain can spend its budget one height at a time

Take the first 1,000, 10,000 or 100,000 actual primes, then allow any further positive even gaps up to 34, 72 or 114, respectively. The improved certificate covers the next **59, 283 and 1,783** appends, versus **58, 281 and 1,782** in [Fermat's exact Pascal completion](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md). The new cutoff is a certificate limit, not a bad continuation.

## Separate the parity budget from the height budget

Use [Neményi's integer strip drain](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md) on the binary old right-edge suffix a, whose starting depth in the full right edge is d. Let the strip contain j synthetic appends, with incoming half-gaps and initial drivers bounded by K. On the suffix's coordinates, put b_0=0 and b_(s+1)=the first old one at or past b_s, plus j. The integer drain guarantees that all drivers of the latest right edge at or beyond d+b_s are at most K−s for s≤K−1 whenever the cuts exist. Before d the original global bound K still applies to every new driver.

The decisive observation is that the Pascal equation does **not** require a binary integer strip: reduction mod 2 commutes with absolute differences even among drivers of height above one. Thus, for each existing b_(s+1)<len(a), the parity word of the terminal diagonal from d+b_(s+1) through the end is a solution of D^j B=a[b_(s+1):]. The exact dyadic minimum w_s of its parity weight is a lower bound on the *integer suffix sum*. If w_s≥K−s−1, every earlier driver in [d+b_s,d+b_(s+1)) is at most one plus its later suffix sum. For s=0 the same argument also covers everything before d. Beyond b_(K−1) each driver is binary, so no further constraint is needed.

Hence one can spend a smaller parity budget precisely when the integer drain has brought down the local height. The final stage asks for one odd driver, not K−1. A failed test is only failure of this sufficient certificate. For each previously unchecked width the replay checks every stage; it does not assume monotonicity in the width. A width j certified here means the next append (number j+1) passes for every bounded continuation.

| Prefix | Gap cap | Newly certified widths j | Last-stage minimum at those widths | First unchecked-by-this-test width |
|---|---:|---:|---:|---:|
| 1,000 primes | 34 | 58 | 11 | 59 |
| 10,000 primes | 72 | 281, 282 | 31, 6 | 283 |
| 100,000 primes | 114 | 1,782 | 21 | 1,783 |

The same distinction is useful in the prime-2 [aligned parity rank fence](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md): a driver must be compared with the weight *later than its address*, not the total weight. Here we use the lower height to reduce the needed local weight. No result about a Cramér bound or indefinitely renewing the strip follows.

## Replay

Use `primeEdge` from [the integer drain](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md) and `pas`, `cost`, `exact` from [the exact Pascal replay](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md). Then append:
```js
function layers(a,K,j,detail=false){
 const n=a.length, next=new Int32Array(n+1); next[n]=n;
 for(let i=n-1;i>=0;i--)next[i]=a[i]?i:next[i+1];
 let b=0, rows=[];
 for(let s=0;s<K-1;s++){
   const B=next[b]+j, need=K-s-1;
   const val=B>=n?0:exact(a.slice(B),j);
   rows.push([s,B,val,need]);
   if(val<need)return detail?rows:false;
   if(B>=n)return detail?rows:false;
   b=B;
 }
 return detail?rows:true;
}
for(const [N,start,want,tail] of [
 [1000,58,59,[11,0]], [10000,281,283,[31,6,0]], [100000,1782,1783,[21,0]]
]){
 const {bin,K}=primeEdge(N);
 const out=[];
 for(let j=start;j<=want;j++){
   const r=layers(bin,K,j,true), last=r.at(-1);
   const ok=r.length===K-1 && last[2]>=last[3];
   if(ok!==(j<want))throw Error(JSON.stringify({N,j,r}));
   out.push(last[2]);
 }
 if(out.join()!==tail.join())throw Error(JSON.stringify({N,out}));
}
```
