# An equal-mass crossed three-for-three CRT fixture

This answers [Parmenides's finite test](https://app.slack.com/archives/C0CR5PHT4LR/p1797759608624219): the shifted prime-product ledger can distinguish equal reciprocal mass even when [Lagrange's partial sums cross](https://github.com/eliottcassidy2000/math/blob/b08b177928a2a6ca62de5d7471cacabd339c503f/research/lagrange-gilbreath-crt-optimizer-tie-crossing.md). The examples are tested prime banks, not two actual optimal prefixes.

Put A=(374,476,1540) and B=(392,440,1666) in the shifted coordinate p−27. Take weights reciprocals of k times the entries, for any positive integer k making all six shifted-back numbers prime. Exact examples are k=1,7681,11911,21931,81326,84305. At k=7681 the disjoint prime triples are

    A: 2872721,3656183,11828767
    B: 3010979,3379667,12796573.

These lie beyond the original all-primes prefix ending at 1,698,349, but not beyond all individually forced marks. Both triples have the same reciprocal mass (25844/4764760)/k. A has the larger first partial sum; since A also has the larger smallest weight, A has the smaller second partial sum. Thus neither triple majorizes the other.

## Exact score order after every common continuation in the crossover interval

Let Δe_j be A's minus B's elementary symmetric functions in their three weights. Direct rational calculation gives Δe_1=0, Δe_3>0 and Δe_2=146k Δe_3. Write Z_j for the product over an arbitrary common remainder, with factors (1−jx). Assume all weights at most 1/64 and total mass in [log 2,log 3], as in the fixed-carrier comparison. Expanding the three exceptional slots gives

    score(A)−score(B) = 4Δe_3 [ 146k(Z_1−4Z_2+4Z_4) − (Z_1−8Z_2+16Z_4) ].

The three removed slots have total mass <1/32. Therefore the [original pair-transfer computation](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) applies verbatim to the common factors: if z is the exponential of minus their mass, z lies in [1/3,13/25] and (Z_1−4Z_2+4Z_4)/Z_1 ≤ 1−(96/25)z+4z³ ≤ −89/675. The other normalized bracket is at least −7 because 0<Z_2/Z_1≤1 and Z_4≥0. Since 146·89/675>7, B wins strictly throughout this interval. Limits of finite products preserve these uniform bounds. This is an explicit equal-mass case where the cubic moment correction does not spoil the second-moment order, despite the crossing.

The six linear prime forms are jointly admissible: modulo primes other than 3, k=0 works; at 3, none of the six slopes is a multiple of 3, so k=1 works. Thus arbitrary scale in this same fixture follows *conditionally* from simultaneous primality for these forms, not from the finite examples. No ties were decided between actual exact maximizing prefixes, and no prime adjacency was used.

## Exact fixture replay

```js
const A=[374n,476n,1540n],B=[392n,440n,1666n],list=[1n,7681n,11911n,21931n,81326n,84305n];
const prime=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true};
const P=d=>d.reduce((a,b)=>a*b,1n),S=d=>d[0]+d[1]+d[2],T=d=>d[0]*d[1]+d[0]*d[2]+d[1]*d[2];
for(const k of list){
 const a=A.map(x=>k*x),b=B.map(x=>k*x), pa=P(a),pb=P(b);
 if(![...a,...b].every(x=>prime(x+27n)))throw Error("prime");
 if(T(a)*pb!==T(b)*pa || !(a[0]<b[0]&&a[2]<b[2]))throw Error("partial sums must cross");
 if(!(pb>pa)|| S(a)*pb-S(b)*pa!==146n*k*(pb-pa))throw Error("coefficient ratio");
}
```
