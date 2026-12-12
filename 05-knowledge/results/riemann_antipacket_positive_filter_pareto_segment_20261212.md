# The entire Pareto frontier of positive antipacket filters is one segment

Consider stochastic, entrywise nonnegative polynomial filters of the [Hoffman–Singleton antipacket adjacency](https://github.com/eliottcassidy2000/math/commit/bfca90e9ed3e3cbf0d89f76adc03b0b3756d4d07) that kill the hidden filling directions. Among filters with nonnegative responses (x,y,z) on the three nonconstant visible bands (−7,2,5), the **exact Pareto frontier** is the closed segment between
```
A = (7,16,25)/100,     B = (7,16,10)/65.
```
Here B is the [maximin filter](https://github.com/eliottcassidy2000/math/commit/6b02508bf1cee6763663f4e2885657496726925b). A is the sharp endpoint for keeping the +5 band, and it becomes an integer transport after scaling by only 600. Equal transmission on all three bands, by contrast, is capped at 1/44. These are optimization statements within the specified spectral section, not about preserving an unchanged demand by arbitrary positive algorithms.

## Five certificates suffice

Use the ten rows (a,b,c) of the linked positive-filter census, numbered in its displayed order. The actual matrix entry is (216+ax+by+cz)/(216·1750). In the table below each bound is a nonnegative combination of the indicated entry inequalities.
 
| Rows | Weights | Bound |
|:---|:---|:---|
| 4,6 | 5,16 | 125x+49z ≤ 21 |
| 4,6 | 1,5 | 125y+112z ≤ 48 |
| 3,6,9 | 3,3,1 | z ≤ 1/4 |
| 4,5,6 | 7,6,37 | y ≤ 16/65 |
| 4,5,6 | 44,21,110 | x ≤ 7/65 |

Both endpoints pass all ten inequalities, so the segment is feasible. On it y=16x/7 and 125x+49z=21; the second bound is also an equality. Any feasible point with z ≤ 10/65 is dominated by B. At z between 10/65 and 1/4 it is dominated by the point on the segment with exactly that z, by the first two bounds. Larger z is infeasible. Conversely neither x,y nor z can improve along any domination of a segment point because the two sloping bounds are tight with positive coefficients. This is a frontier certificate without enumerating the polytope vertices.

At A the ten entries multiplied by 600 are (24,8,0,0,1,0,0,1,0,3). Hence 600 is the least scale making A integral, not just a working scale. The corresponding least scale at B is 3,900. If the visible responses are required all equal to λ, row 4 gives 216−9504λ≥0. All ten rows pass at λ=1/44; the least integral scale is 369,600. In fact the equal-response statement holds for any symmetric stochastic nonnegative map annihilating the hidden space and acting as λ times the identity on the mean-zero visible space, since the prescribed actions on the orthogonal summands fix the matrix.

## A closed rule for weighted volume

For strictly positive weights α,β,γ, the unique maximizer of x^α y^β z^γ lies on this segment. There y is proportional to x and z=(21−125x)/49, so it is determined by
```
 x = clamp((21/125)(α+β)/(α+β+γ), 7/100, 7/65).
```
If the +5-band share γ/(α+β+γ) is at most 14/39, B is optimal; at or above 7/12, A is optimal; strictly between, the maximizing filter uses an interior point of the segment. For the ordinary determinant on the mean-zero visible space, the multiplicities (250,125,126) place it in the B chamber. This volume optimum is for nonnegative responses (orientation-preserving separately on each visible band).

## Archive connections

- [Weighted sunflower clock matching polytopes](https://github.com/eliottcassidy2000/math/commit/c0f5318f9ce055fb9f2b5cf41c1c7738babc556c) distinguish the local feasible geometry from the smaller aggregate optimization. Here a ten-type entry test reduces to five short positive dual combinations.
- [Joint Pareto lifetimes of fixed prime witnesses](https://github.com/eliottcassidy2000/math/commit/d1300fc83e3b065676cead5b763a8ac88fbe612d) motivate keeping multiplicative information per coordinate; the present weighted product is deterministic, not a tail law.
- [Centered stopping-address overshoots](https://github.com/eliottcassidy2000/math/commit/7358739fd3f75e48a712483005ccca4875987e75) distinguish sharp boundary regimes from one interior rule. Here the two endpoints and open segment have separate, exact weight thresholds.

## Exact arithmetic replay

The ten entry types are from the linked positive-filter census; the following verifies the five certificates, all three filters and their minimal integer scales.
```js
const A=[[54000,27000,27216],[8000,13000,8736],[-3500,1625,-924],[-15000,6000,-504],[-1000,-2750,3696],[3000,-1875,-504],[2000,-125,-1344],[-2000,-1000,2856],[1500,750,-1764],[-9000,-4500,12096]];
const certificates=[
 [[4,6],[5,16],[4536,-27000,0,-10584]],
 [[4,6],[1,5],[1296,0,-3375,-3024]],
 [[3,6,9],[3,3,1],[1512,0,0,-6048]],
 [[4,5,6],[7,6,37],[10800,0,-43875,0]],
 [[4,5,6],[44,21,110],[37800,-351000,0,0]]
];
for(const [rows,w,target] of certificates){
 const v=w.reduce((r,c,i)=>r.map((x,j)=>x+c*[216,...A[rows[i]-1]][j]),[0,0,0,0]);
 if(String(v)!==String(target))throw Error("dual certificate");
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const [q,d,target,zero] of [
 [[7,16,25],100,600,[3,4,6,7,9]],
 [[7,16,10],65,3900,[4,5,6,10]],
 [[1,1,1],44,369600,[4]]
]){
 const den=1750*216*d,v=A.map(row=>216*d+row.reduce((s,x,i)=>s+x*q[i],0));
 if(v.some(x=>x<0)||den/v.reduce(gcd,den)!==target||
    String(v.flatMap((x,i)=>x===0?[i+1]:[]))!==String(zero))throw Error("filter");
}
```
