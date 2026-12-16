# Sharp finite clearance bounds from two incoming moments

For the [frozen twelve-mark cohorts](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md), keeping only the first two count moments at cap 359 still gives exact *best possible bounds*, but very weak crossover certificates. The same two three-point count laws are extremal at every later cutoff. Notably the 0-hit cohort really passes the 1-hit cohort at 33,331, but mean and variance alone cannot certify this ranking anywhere through 200,000.

## Universal finite bounds

Let X be an incoming count supported on integer sites 0,...,N. Write m=E[X], v=E[X²]. For m>0, set k=min(N−1,floor(v/m)); if m=0 the law is point mass at zero. The upper law lives on {0,k,k+1}, with masses at k and k+1 equal to ((k+1)m−v)/k and (v−km)/(k+1). The remaining mass is at zero. For N=1 keep the law itself. The first two displayed masses are nonnegative. The zero mass is nonnegative because E[(X−k)(X−k−1)]>=0 on the integer grid. For the lower law apply the same moment prescription to N−X and reflect back.

Let f(j) be the clearance chance of j named live sites in a clean wheel with those sites taken from N available. Its third forward difference is
```
Δ³ f(j) = −Pr(the first j clear and the next three all survive).
```
This follows by inclusion–exclusion, using the exchangeability of all N named sites. In particular all third divided differences on arbitrary distinct integer knots are nonpositive. To see this, insert any missing integer y between the extreme knots: the divided difference is a convex combination of the two differences obtained by adjoining y and dropping either the first or the last knot, with weights (y−first)/(last−first) and (last−y)/(last−first), respectively. Induct until the knots are consecutive.

The quadratic interpolant through 0,k,k+1 majorizes f on the grid. The signed interpolation remainder is a nonpositive third divided difference times j(j−k)(j−k−1), a nonnegative product on the grid. Taking expectations gives the upper bound, attained by the displayed law because it matches the two moments and is supported on interpolation knots. Reflecting changes the sign of the third difference and proves the lower bound. The proof works for any finite clean tail and neither support depends on the cutoff.

## What two moments recover on the frozen cohorts

At cap 359 the cohort with g initial new hits has full support 0,...,11−g. For all four cohorts the upper support is {0,N−1,N} and the lower support is {N−2,N−1,N} with N=11−g. The table compares counts, not normalized probabilities: scale each law by its known incoming cohort mass. The final column is the first cutoff where the lower bound for the first cohort strictly exceeds the upper bound for the second. It is an earliest certification, not a claim about later recrossings.

| Cohorts (first vs second) | Actual first overtake | First certificate from two moments |
|---|---:|---:|
| 0 vs 1 | 33,331 | none through 200,000 |
| 0 vs 2 | 1,231 | 47,441 |
| 0 vs 3 | 547 | 5,113 |
| 1 vs 2 | 499 | 48,677 |
| 1 vs 3 | 373 | 4,423 |
| 2 vs 3 | 367 | 8,369 |

At 367 the upper for the first cohort already exceeds the lower for the second in every row; in particular no earlier stage of the two-moment comparison at or beyond the first clean prime can give an earlier clear bracket than the indicated waypoints. The supplied loop records the strict first certifications.

Replay: take the incoming integer vectors W from the [all-order moment replay](https://github.com/eliottcassidy2000/math/blob/2164d377c4bb533d84d21ea2930f694467a55340/research/gilbreath-frozen-cohorts-all-order-asymptotic-moment-expansion.md) at cap 359 and its prime list P through at least 200,000. Run this after the W calculation. No floating-point comparisons are used.

```js
function extremum(w,N,reflect){
 let z=0n,m=0n,v=0n;
 for(let j=0;j<=N;j++){
   const t=BigInt(reflect?N-j:j);
   z+=w[j]; m+=t*w[j]; v+=t*t*w[j];
 }
 const K=v/m<BigInt(N)?v/m:BigInt(N-1), k=Number(K), d=K*(K+1n);
 const hi=K*(v-K*m), mid=(K+1n)*((K+1n)*m-v);
 const T=j=>reflect?N-j:j;
 return {d,sp:[[T(0),z*d-hi-mid],[T(k),mid],[T(k+1),hi]]};
}
const B=W.map((w,g)=>[extremum(w,11-g,true),extremum(w,11-g,false)]);
const F=Array(12).fill(0n);F[0]=1n;
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push({i,j});
const value=x=>x.sp.reduce((s,[j,w])=>s+w*F[j],0n);
for(const q of P){
 if(q<=359||q>200000)continue;
 const a=BigInt(q-12);
 for(let j=11;j>0;j--)F[j]=F[j]*(a-BigInt(j))+F[j-1]*BigInt(j);
 F[0]*=a;
 for(const r of pairs){
   const [il,iu]=B[r.i], [jl,ju]=B[r.j];
   if(!r.open&&value(iu)*jl.d>value(jl)*iu.d)r.open=q;
   if(!r.cert&&value(il)*ju.d>value(ju)*il.d)r.cert=q;
   const raw=x=>W[x].reduce((s,w,j)=>s+w*F[j],0n);
   if(!r.actual&&raw(r.i)>raw(r.j))r.actual=q;
 }
}
console.log(pairs);
```

This bound is sharp among *all* integer count laws with the prescribed support and moments. It does not assert that the hypothetical extremal incoming laws can themselves be produced by a CRT wheel. Nor does clearance measure endpoint primality.
