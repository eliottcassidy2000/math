# Long bounded-height runs force exceptional mean gaps, without a maximum-gap cap

Fix d,K≥1. Let R consecutive actual row-d Gilbreath heights use at most K distinct integers, with their R+d input half-gaps between primes in [X,2X]. The palette may be chosen separately for each run. Let μ be the arithmetic mean of those input half-gaps. There is an absolute constant C such that, writing M=2^d K, L=log(2+2dμ),

    log(2+R) ≤ C M(d+1)L log(2+M(d+1)L).

For fixed d,K this is R≤exp(O_(d,K)(log(2+μ) loglog(3+μ))). This is a bound in terms of the **actual mean within that run** and does not assume a Cramér or other maximum-gap bound. Equivalently, at fixed d,K a run of length R forces μ≥exp(c_(d,K) log R/loglog R) for large R.

**Density consequence.** For every fixed A>0, choose a sufficiently large C_(d,K,A) and let

    R_X = ceil(exp(C_(d,K,A) loglog X · logloglog X)).

Among actual prime starts in [X,2X], the number beginning an R_X-block with at most K exact row heights is O_(d,K,A)(X/(log X)^A), without any conjectural gap cap. Exclude the final R_X+d positions if their input windows cross 2X; their number is X^o(1), so this does not change the bound. This gives a nearly-polylogarithmic upper cutoff for almost all starts at fixed d,K, not a uniform cutoff in X for the exceptional starts.

## Keep only windows whose *initial prefix* is cheap

Let H be the input span plus one, so H=2(R+d)μ+1≤X+1. Take r=ceil((d+1)L), and assume R≥2(r+d), since smaller R satisfies the claim. Among the R−r+1 eligible r-block starts, sum the first d half-gaps of each. Each original gap occurs in at most d of these first-prefix sums, so their total is ≤d(R+d)μ. With G=ceil(8dμ), at least R/2 starts (or R/3 after harmless endpoint rounding) have initial prefix sum at most G. No start is discarded merely for having a very large later gap.

At each cheap start, choose the first d gaps in at most G^d ways. Then prescribe the r exact output heights from the run's palette, K choices per site. Once preceding gaps are fixed, the newest gap maps to the apex by composing d one-dimensional absolute-difference folds, through the reflected boundary. It has at most 2^d preimages for an exact height, including ties. This is the [scalar inversion bound](https://github.com/eliottcassidy2000/math/blob/2ac63987009541eadd2978bb6f1dd7490bcddeeb/research/gilbreath_growing_depth_and_run_dimension_uniform_prime_sieve_20261214.md). Hence at most G^d M^r admissible patterns of prime offsets can occur among the cheap starts. The rest of each pattern may have very large gaps, but every offset lies in the same span H.

Use [Hardy's dimension-explicit interval sieve](https://github.com/eliottcassidy2000/math/blob/1ce23c64d1101ccc90fc570aaf99502bcd8fced5/research/hardy_gilbreath_growing_joint_sieve_conditional_bounded_height_run_20261214.md), in its sharpened Selberg form: for k distinct offsets in [0,H], the number of launches with all k primes in our span, all exceeding H^(1/4), is ≤C₁ H[C₂ k loglog(3H)/log H]^k when log H≥C₃ k loglog(3H). Take k=d+r+1. The primes exceed H^(1/4) since they lie in [X,2X]; bounded small X can be absorbed. Combining with the cheap-start lower bound gives

    R/3 ≤ C₁ H G^d M^r · [C₂ k loglog(3H)/log H]^k.

Since H/R=O(μ), and μG^d≤exp(C₄r) by our choice of r, this is impossible whenever the bracket is ≤e^(−C₅)/M for a sufficiently large absolute C₅. That occurs for log H≥C₆ M k log(2+Mk), by monotonicity of the logarithmic ratio and enlargement of C₆. Because k≍(d+1)L and H≥R, the stated upper bound follows. Relative to the maximum-gap argument, only the first d gaps at a positive fraction of starts need to be moderately sized. This local bookkeeping rather than a median assumption allows rare giant gaps elsewhere in the run.

## Count intervals even when their palettes vary

For each R_X-block of the stated kind, the length bound forces mean at least (log X)^A after enlarging C_(d,K,A). Thus its R_X+d half-gaps have total at least (R_X+d)(log X)^A. Sum over all such starts wholly inside the band. Every raw gap belongs to at most R_X+d of their input intervals, and the sum of the band's half-gaps is at most X/2. Cancelling the identical overlap multiplicity proves the density estimate. The same argument works in any physical interval inside the band, replacing the numerator X by its length, for windows wholly contained in it. No independence or upper gap assumption is used.

The [total-span simplex saving](https://github.com/eliottcassidy2000/math/blob/f6738478e5fbc781b7700b6d8cba7aedc9e5b39c/research/gilbreath_growing_sieve_total_span_simplex_factorial_saving.md) suggests sharpening the prefix count when d grows. The [two-row curvature floor](https://github.com/eliottcassidy2000/math/blob/328f0a7cf000252ef7d83a0561ed48af2fcac843/research/gilbreath_first_two_rows_quantitative_prime_curvature_floor_20261214.md) is a complementary actual-prime use of the *sum* of gaps instead of a cap. Here no curvature is assumed, but the exact height alphabet is bounded. This leaves parity and divisibility runs with freely varying heights, and the global Cramér-scale upper-gap question, unresolved.

## Finite replay (not used in the proof)

```js
function finiteCheck(){
 let x=1000000,H=32768,z=new Uint8Array(x+H+1),a=[];
 for(let i=2;i*i<z.length;i++)if(!z[i])for(let j=i*i;j<z.length;j+=i)z[j]=1;
 for(let i=x+1;i<z.length;i++)if(!z[i])a.push(i);
 let g=a.slice(1).map((v,i)=>(v-a[i])/2),rows=[],b=g;
 for(let d=1;d<=4;d++){
  b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));
  for(const K of [2,3,4]){
   let cnt=new Map(),s=0,R=0,start=0;
   for(let t=0;t<b.length;t++){cnt.set(b[t],1+(cnt.get(b[t])||0));
     while(cnt.size>K){const u=b[s++],n=cnt.get(u)-1;if(n)cnt.set(u,n);else cnt.delete(u);}
     if(t-s+1>R){R=t-s+1;start=s;}
   }
   let P=g.slice(start,start+R+d),mu=P.reduce((a,b)=>a+b,0)/P.length;
   rows.push([d,K,R,mu,Math.max(...P)]);
  }
 }
 return rows;
}
console.log(finiteCheck()); // depth, palette size, longest run, mean input half-gap, maximum
```
