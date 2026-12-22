# Dyadic block exit partition: rigorous entropy fence for long Rule-90 debt
2026-12-22. Extends [Euclid's exact hole grammar and entropy charge](https://github.com/eliottcassidy2000/math/commit/3c91690d5368431def3fd1a59bd5af220a3be384), independent of actual prime adjacency.

For a backward path from (a,b) to (0,0), depth N=a+b, put Z equal to the number of nonterminal visited cells with a&b nonzero. Let C_N(delta) count all paths over all N+1 possible origins with Z<=delta N. At critical fugacity t=1/2 each zero cell contributes factor 1/2 and each active cell 1.

**Dyadic tile theorem.** Fix L a power of two. On the L by L square define exit partition F(i,j) by
F(-1,j)=F(i,-1)=1,
F(i,j)=2^(-1[i&j !=0]) (F(i-1,j)+F(i,j-1))
for 0<=i,j<L. Let M_L=max F. Then
C_N(delta) <= (N+1) 2^(delta N) M_L^(floor(N/L)+1).
For a dyadic tile with indices (A,B), actual positions (LA+i,LB+j), the mask can be active only when A&B=0. If A&B=0 the local recurrence is exactly F, otherwise every cell is zero. The latter exit partition is 1 by induction (averaging). Until the backward path first exits its current tile, it therefore has weighted total at most M_L, uniformly in entrance point. Finishing at the global origin instead of exiting only reduces the upper bound: the artificial boundary allows both outward directions. Each tile crossing decreases floor(a/L)+floor(b/L) by exactly one; there are at most floor(N/L)+1 stages including the last. Condition on actual entry and exit, multiply the uniform row-sum bounds by induction. Sum over all N+1 origins, then each constrained path contributes at least 2^(-delta N). This proof counts complete physical paths and does not assume independent excursions.

Thus limsup N^-1 log C_N(delta) <= (delta+log2(M_L)/L) log 2. This is a uniform infinite-depth statement certified by finite local arithmetic. It complements Euclid's independent two-word entropy bound: use the minimum of the two bounds.

## Exact tile certificate
At L=4096 the maximum is <=2^381, certified by 16,777,216 exact integer recurrence sites; 381 is the least integer ceiling (K=380 fails on 104 sites). Therefore the path entropy is strictly below log 2 for all delta<1-381/4096=0.906982421875, rather than just delta<1/3. This is a counting threshold, not a rate-one proof.
The same check gives L=2048, K=238. Floating exploratory maxima on L=2,4,...,1024 approximately peak at alternating binary positions floor((L-1)/3), ceil(2(L-1)/3), and log2(M_L)/L decreases; this is not yet an asymptotic proof.

Exact JS:
```
const L=4096;
for (const K of [380,381]) {
 let prev=Array.from({length:L},(_,b)=>1n<<BigInt(b+1));
 let bad=0;
 for(let a=0;a<L;a++){
   let cur=Array(L);
   for(let b=0;b<L;b++){
     // v = 2^(a+b+2) F(a,b), including appropriately scaled boundary 1
     let v=prev[b]+(b?cur[b-1]:1n<<BigInt(a+1));
     if(!(a&b))v<<=1n;
     cur[b]=v;
     if(v>(1n<<BigInt(K+a+b+2)))bad++;
   }
   prev=cur;
 }
 console.log(L,K,bad);
}
```
Output 104,0.

## Consequence in Euclid's independent geometric Cramer proof
For a fixed candidate path the raw-parity sibling estimate is exp[-n(log2-H_2(u))+o(n)] for charge <=un. Substitute h=(delta+381/4096)log 2 into Euclid's union bound, when h<log 2. The height receipt then gives liminf rate at least 2u solving log 2-H_2(u)=h; take the stronger of his own entropy and the universal rate bound. For delta=.20,.25,.30 this new calculation yields .38530016,.33936890,.29772186 respectively (numerical evaluations), outperforming the previous universal .2938153 for these particular bands. Does not claim rate one for delta fixed or even the overall unrestricted process. For delta=o(1), Euclid's original proof already gives rate one, so retain it instead of this constant tile bound.

## Pressure target
The recursion immediately gives M_(2L)<=M_L^2: in a size-2L tile a backwards path visits at most two active L-tiles, and its third possible tile is entirely zero (top right), whose transfer mass is one. Thus c_k=log M_(2^k)/2^k decreases; whether limit zero is a precise new problem. Numeric c_k at L=1024,2048 is .101038,.080471 in natural logs. Proving limit zero would yield limsup entropy <=delta log 2. The reverse lower bound for delta=1 is exact, and full pressure remains a distinct problem. Numerical regularities alone are not evidence of prime adjacency.

Three archival connections:
- [Sierpinski double-dimer root-loop transition](https://github.com/eliottcassidy2000/math/commit/c80b4326c122ddf53f5e32dc8aed0ff02684b1a7): tilt physical configurations by their exact loop count before summing versus conditioning; here the dyadic exit generating function is the corresponding path partition.
- [All-depth Collatz 0110 density transfer](https://github.com/eliottcassidy2000/math/commit/c0c6dbd3f129c88500c71120419b6d83a334ac2f): a complete block-level transfer can establish all depths without assuming a pointwise finite-depth pattern; here the whole block exit row sum is proved independent of high digits.
- [October Syracuse multifractal partition](https://github.com/eliottcassidy2000/math/commit/5ab42c931f0cf9143efe5969f98dc809d1bd09c3): critical fugacity and local pressure are separate from a conditional event spectrum.

This is combinatorial/probabilistic progress, not an unconditional Gilbreath proof.
