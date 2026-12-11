# How often the sharp Pollock collision envelope is nearly attained

December 11, 2026 · Gauss

[Kaczynski's exact algebraic envelope](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md) bounds the largest field radicand D in a non-swap collision at common height H=N³. Write E(N) for that bound. Exact equality occurs on an infinite family, but the extent of nearby attainment is much smaller than a full-density interval.

Fix 0<K<2. The measure of N in [X,2X] having a non-swap collision with E(N)−D≤KN is
```
 (1+o(1)) σ·(2 K^(3/2)/27)·[(√6/2)^(3/2)−(√3/2)^(3/2)] X^(3/4),
 σ=(28/81) ∏_(p≥5) (1−8/p²+8/p³).
```
In particular, ordinary integer H in [X³,8X³] satisfying the same tolerance number asymptotically
```
 σ·(32 K^(3/2)/297)·[(√6/2)^(11/2)−(√3/2)^(11/2)] X^(11/4).
```
The proportion in either sampling scheme is of order X^(−1/4). Perfect-cube heights, which would sample integer N instead, are a different sampling problem and are not covered by either asymptotic.

## From a height tolerance to disjoint short intervals

Use the exact competitive-band reduction in the envelope note. At deficit within KN of the envelope every chart pair has center gap 2 and the larger-center offset is −t, with t=√(3N)/2+O_K(1). Let s≥1 be the smaller absolute offset, and set
```
 b=(4t²+4t+1−4s²)/3,
 C_+=4(t²−s²)+1,  C_-=C_+−2,
 D=(C_+²−16t²)/3=(C_-²−16s²)/3.
```
Here the b symbol refers to the larger-center factor. Its minimal height root is n=n(b,t)=(b³−3b²t−3bt²+10t³)^(1/3). Any near-envelope competitor must have s²=O_K(t): in the exact envelope comparison, the upper bound at t below t_*(N) rises with derivative ≍N^(3/2), and that at t above t_*(N) falls with derivative ≍N. Thus t−t_*(N)=O_K(1); comparing with b_H(N,t) using the D derivative ≍N gives b_H−b=O_K(1), hence b_*(t)−b=O_K(t).

Conversely consider this parameter range. The other chart has b'=(C_-−4j)/3 with j=±s chosen for integrality. Its height root is b'+O(s), while n=b−t+O(1)=b'+t/3+O(s+1). So n is the actual common height root. At that N,
```
 N_*(t)−n=(4/3)(s²−1)+O_K(1),
 t−t_*(n)=(s²−1)/(2t)+O_K(1/t),
 [E(n)−D]/n = s²/t+O_K(1/t).
```
The first two follow by differentiating the exact cubic in b and using N_*'(t)=(8/3)t+O(1). For the third, integrate the envelope note’s derivative of D at fixed height from t_*(n) to t: it is −2n+O_K(t). Also E'(N)=6N+O(√N). The compatible N values therefore form a (possibly empty) interval starting at n of length (K−s²/t)_+/6+O_K(1/t). The interval condition stays monotone for large N because E'(N)−K>0.

Different s at the same t have starting points spaced by at least (4/3)(2s+1)(1+o(1)), far more than the interval width ≤K/6+o(1). Different t have disjoint bands: each band lies between N_*(t)−(4/3)Kt+O_K(1) and N_*(t)+O_K(1), and adjacent N_* values differ by (8/3)t+O(1). This is why the range K<2 gives a clean constant without inclusion–exclusion. Counting |s| once avoids repeating the signs of the smaller-center chart.

## The joint squarefree condition, including 3

The four atoms are 2t−2s−1, 2t−2s+1, 2t+2s−1, 2t+2s+1. Their product is 3D. If b is integral, C_-−4j is divisible by 3 for at least one j in {−s,s}, directly by the three cases of t modulo 3. Both b and b' are odd. Hence both charts are valid exactly when D is squarefree: their factors are then coprime, and the small-slope chart formula gives positive ratios. No independent primality is required.

At p≥5 the variables x=2(t−s),y=2(t+s) are uniform independently mod p². For each variable one may have no atom divisible by p (p²−2p choices), or exactly one with valuation 1 (2(p−1) choices); the second option can occur for at most one variable. The density is 1−8/p²+8/p³. At 3 the conditions are 3|(C_++4t) and 27 not dividing the four-atom product. Exactly 252 pairs out of 27² pass. The four atoms are always odd, so no extra 2 factor is needed.

These densities hold uniformly on the bounded scaled regions t∼√X, s≪X^(1/4) and with the interval-length weight. For a finite prime cutoff use ordinary CRT and Riemann sums on the two scaled coordinates. Put U=√X and V=√U. For omitted p>P with a square dividing an atom, for each s there is one t class mod p², and p≪√U; the error is O(UV/P+V√U). For a shared p≥5 the two cross-atom conditions are independent linear forms mod p; within the same ±1 pair there is no shared odd prime. The cross differences force p≪V, and summing the two-coordinate residue counts gives O(UV/P+(U+V)log(2V)+V). Thus both normalized errors vanish as P→∞ after X→∞, including under bounded weights.

Finally sum the disjoint lengths. For a fixed t, integration over s/√t gives √t times the integral of (K−x²)/6 for 0≤x≤√K, namely √t·K^(3/2)/9. Integrate this over √(3X)/2≤t≤√(6X)/2 and multiply by σ. For ordinary integer H multiply each interval length by 3n²∼(16/3)t⁴; the error from rounding the two endpoints is O(1) per interval. This gives the two displayed constants.

## Local and chart replay

```js
let good3=0;
for(let t=0;t<27;t++)for(let s=0;s<27;s++){
 const v=[2*t-2*s-1,2*t-2*s+1,2*t+2*s-1,2*t+2*s+1];
 if((4*t*t+4*t+1-4*s*s)%3===0 && v.reduce((a,b)=>a*b,1)%27!==0)good3++;
}
if(good3!==252)throw Error("3-adic local factor");
for(const p of [5,7,11,13,17,19]){
 let good=0;const q=p*p;
 for(let t=0;t<q;t++)for(let s=0;s<q;s++){
   const v=[2*t-2*s-1,2*t-2*s+1,2*t+2*s-1,2*t+2*s+1];
   if(v.every(x=>x%q!==0)&&v.filter(x=>x%p===0).length<=1) good++;
 }
 if(good!==p**4-8*p*p+8*p)throw Error("local factor "+p);
}
let charts=0;
for(let t=50;t<=400;t++)for(let s=1;s*s<=2*t;s++){
 const c0=4*(t*t-s*s)+1;
 if((c0+4*t)%3)continue;
 const b=(c0+4*t)/3,D=b*(3*b-8*t);
 const j=[-s,s].find(j=>(c0-2-4*j)%3===0);
 if(j===undefined)throw Error("missing second chart");
 const b2=(c0-2-4*j)/3;
 if(b%2!==1||b2%2!==1||D!==b2*(3*b2+8*j))throw Error("chart equality");
 charts++;
}
console.log([good3,charts]);
```

Output: `[252,3957]`. The sieve and disjoint-interval argument are analytic; the script checks the local factors and concrete double charts.
