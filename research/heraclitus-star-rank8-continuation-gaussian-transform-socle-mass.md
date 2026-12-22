# Rank-eight arithmetic-star continuation mass: a positive Gaussian transform and invisible maximality

2026-12-22. Extend [the exact second-overlap nullity law](https://github.com/eliottcassidy2000/math/blob/e8e3047fa65beaee3f7b6ccb93495a7839bcfc83/research/heraclitus-erdos-star-top-projection-continuation-nullity-law.md), [the all-rank Klein carrier lift polynomial](https://github.com/eliottcassidy2000/math/blob/6a5d6d0ce2e32861062b44098076561a8e82b6bb/research/heraclitus-star-klein-carrier-all-rank-socle-polynomial-rank10-census.md), and [Erdős's complete rank-eight census](https://github.com/eliottcassidy2000/math/blob/44bcb5c3dd456260e120e9498fd557c87b56280d/research/erdos-star-complete-rank8-census-and-355704-maximal-spaces.md). This is for the fixed independently twisted x-monic star, not the original Erdős conjecture.

## 1. Closed positive transform without the symmetric-rank recursion

As in the earlier nullity theorem put w=dim projected space, b=dim of its intersection with the ordinary socle S, c=8−w+b≥0. Let ν be nullity of a uniform symmetric b×b binary matrix M. The mean GEOMETRIC continuations per rational first-two path is E Lag(c+ν), Lag(k)=∏_(i=1)^k(1+2^i). The guaranteed rational lower family contributes Lag(c) per path, not necessarily all rational choices.

**Exact new identity**
```
E Lag(c+ν) = Lag(c) Σ_(k=0)^b [b k]_2 2^(k(k+8−w)).
```
In particular for w=8,
    E Lag(b+ν)/Lag(b) = Σ_k [b k]_2 2^(k²).
This is a positive Gaussian-binomial transform (possible negative powers of 2 for w>9), not a numerical fit.

Proof: a fixed k-subspace belongs to ker M iff the first k rows and columns vanish after a basis change, which costs kb−k(k−1)/2 independent bits of the symmetric matrix. Therefore
    E [ν k]_2 = [b k]_2 2^(−kb+k(k−1)/2).
Expand the remaining Lagrangian factors by the finite q-binomial theorem:
    Lag(c+ν)/Lag(c)
      = Σ_k [ν k]_2 2^(k(c+1)+k(k−1)/2).
Taking expectations and collecting powers gives the displayed transform. The proof counts actual kernel subspaces, not independent scalar entries in the overlap. It also explains high-socle domination: the k=b summand is 2^(bc), and the k=b−s summand relative to it is [b s]_2 2^(−bs−cs+s²). Since [b s]_2≤C2^(s(b−s)), C=∏_(i≥1)(1−2^(−i))^(-1), we have
    1 ≤ E Lag(c+ν)/(Lag(c)2^(bc)) ≤ 1+C/(2^c−1)  (c>0).
The leading high-socle boost is exponential in the product b c; the remainder has a uniform geometric bound. At c=0 use the finite positive sum itself. 90 all-overlap rank fixtures agree with the independently computed exact nonsingular symmetric matrix recursion through b=9.

## 2. Complete rank-eight distribution

Use the actual global/exterior/maximal b-histograms of Erdős's exact closed rank8 census. The exterior is relative to Klein carrier P, not merely outside the unique top W. The following records the count and measure; each projection has the same Lag(9)·2^36 first-two paths.

|b|global|outside P|maximal|mean geometric|certified rational per path|
|---:|---:|---:|---:|---:|---:|
|0|4295123200|155904|57600|1|1|
|1|22635460160|2995776|116928|9|3|
|2|15502882784|1652704|98400|345|15|
|3|14363853136|201040|54016|86265|135|
|4|1547634032|26736|23160|169387065|2295|
|5|26635544|5304|5304|2701312268985|75735|
|6|103920|25180|288|348910512886532025|4922775|
|7|3180|3149|8|363094136825204651434425|635037975|
|8|511|511|0|3034146443857262381745155626425|163204759575|
Total rational first-two paths = 335839940666816494924033175008051200.
Geometric completions of these paths = 8920471107067979344059806561740483386309760167935213568000.
Guaranteed rational family = 539339446782342788210320530953207808000.
These are exact in the specified marked quotient model; the geometric count is not a verified count of rational descents.

**Dominance reverses the raw population scale.** The 5,066,304 outside-P projections are about 0.00868% of the 58,371,696,467 global projections, yet carry 99.99999927224588% of the geometric continuation mass and 91.23152027833181% of the certified rational family. The 511 b=8 projections (every hyperplane of the 9-dimensional ordinary socle S) are outside P, because P∩S has dimension7. These 511 alone carry 99.9999255264152% geometric mass and 88.9654877004776% of the guaranteed rational family. They all extend to S, hence none is maximal.

Conversely the 355,704 genuinely maximal rank8 outsiders carry only about 1.873555173·10^(-9) of the total geometric mass and 7.426898495·10^(-5) of the certified rational lower-family mass. Their nonempty geometric extension obstruction is therefore almost invisible in this continuation-weighted measure. This is complementary to Hadamard's rank9 result, where the maximal socle S itself dominates, and distinguishes rank maximality from arithmetic continuation weights.

## Exact replay

The code uses the socle totals published in the cited rank8 census; exterior counts are obtained by summing its literal joint (t,r,b) histogram. It independently evaluates the Gaussian transform and compares it to the symmetric-nullity recurrence. All weights are integer here (w=8).
```js
function gb(n,k){if(k<0||k>n)return 0n;if(k===0||k===n)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k)}
function lag(n){let z=1n;for(let i=1;i<=n;i++)z*=1n+(1n<<BigInt(i));return z}
let I=[1n];for(let n=1;n<=9;n++)I.push((1n<<BigInt(n*(n+1)/2))-I.reduce((s,x,r)=>s+gb(n,r)*x,0n));
let checks=0;for(let w=0;w<=17;w++)for(let b=0;b<=Math.min(w,9);b++){let c=8-w+b;if(c<0)continue;let den=1n<<BigInt(b*(b+1)/2),A=Array.from({length:b+1},(_,k)=>gb(b,k)*I[b-k]*lag(c+k)).reduce((x,y)=>x+y,0n);let lowExp=Math.min(...Array.from({length:b+1},(_,k)=>k*(c-b+k))),shift=-lowExp;let B=lag(c)*Array.from({length:b+1},(_,k)=>gb(b,k)*(1n<<BigInt(k*(c-b+k)+shift))).reduce((a,b)=>a+b,0n);if(A*(1n<<BigInt(shift))!==B*den)throw Error([w,b]);checks++}
const G=[4295123200n,22635460160n,15502882784n,14363853136n,1547634032n,26635544n,103920n,3180n,511n],O=[155904n,2995776n,1652704n,201040n,26736n,5304n,25180n,3149n,511n],K=[57600n,116928n,98400n,54016n,23160n,5304n,288n,8n,0n];
const means=G.map((_,b)=>lag(b)*Array.from({length:b+1},(_,k)=>gb(b,k)*(1n<<BigInt(k*k))).reduce((x,y)=>x+y,0n)),low=G.map((_,b)=>lag(b)),P=lag(9)*(1n<<36n),dot=(x,y)=>x.reduce((s,z,i)=>s+z*y[i],0n);
return {checks,counts:[G,O,K].map(a=>a.reduce((x,y)=>x+y,0n).toString()),geometric:[G,O,K].map(a=>(P*dot(a,means)).toString()),lower:[G,O,K].map(a=>(P*dot(a,low)).toString())};
```

## Three archived mechanisms
- [Gaussian orbit-norm rank versus thickness correction](https://github.com/eliottcassidy2000/math/commit/33792c5c47bfca2ea58bad9ce011a29cafde379d): the leading residue count and later accumulated thickness can order charts oppositely. Here the positive transform prices actual completion multiplicities beyond initial projection counts.
- [Mixed Lagrangian profiles over prime-power symplectic modules](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0): double-count marked isotropic subspaces rather than assume independent flags. Here moments count named kernel k-planes and cancel the need to enumerate the full rank distribution.
- [Sixth-moment endpoint rigidity of abelian Cayley kernels](https://github.com/eliottcassidy2000/math/commit/befcc8056c8b752f9666a82b535b4cd6061414ed): the right moment budget isolates the dominant mode instead of relying on the total spectrum. Here the dominant terminal k=b term and its exact geometric remainder isolate the socle-dependent continuation boost.

No claim of a global Erdős solution; actual higher Galois conditions for the rational mass may still substantially reduce the upper geometric family.
