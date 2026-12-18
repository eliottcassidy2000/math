# A chorded Gauss wedge and a literal Chan–Pak tournament

## The pictured quadrangle and its staircase

Write the four corners as (0,R), (0,R−c), (R−a,0), (R,0). The missing corner of the rectangle is on the circle, so the rectangle diagonal b has length R. The outer radius-to-radius chord is d=√2R=√2b; the quadrangle's area is [R(a+c)−ac]/2. The rectangle's own diagonal b is not the radius-to-radius chord.

For integer R, put m=floor(R/√2). The count G(R) of lattice points in the disk is
```
G(R) = 1 + 4R + 4m + 8 Σ_{j=1}^m (floor(sqrt(R²−j²))−j).
```
The sum counts the strictly interior part of one octant after removing its two named legs. Those two legs have different stocks, R and m. For a chord parallel to d, write x+y=s; then its lattice points are exactly the values h=x−y with h≡s (mod 2), |h|≤s, and h²≤2R²−s². This is an exact discrete staircase, not a new error bound for the Gauss circle problem.

This also reads the 1/8 multiplication wedge in adapted coordinates. The same ordered point gives
```
2(x²+y²) = s²+h²,   4xy = s²−h².
```
Given both norm and product, the wedge point is recovered by taking the ordered nonnegative square roots of x²+y²±2xy. Over an odd modulus the inverse linear coordinates still exist, but one must keep the coherent choices of square roots. The order-two determinant of this coordinate change over the integers is the same parity mark as the staircase chord condition.

## Finite-prime direction tags on the very same circle

If U and V are vectors of common length R and their chord has length ℓ, then det(U,V)^2=ℓ²(R²−ℓ²/4). A chord length cannot recover the sign of that determinant. The determinant itself, after choosing lifts, gives a concrete tournament whose Hamiltonian paths can be counted.

For p≡3 mod 4, reduce rational unit-circle points with p-unit denominators to U,V in F_p² with x²+y²=1. Retain one oriented representative per projective direction among these points. Unequal directions have nonzero determinant, so orient U→V when det(U,V) is a square. Exactly one direction wins because −1 is a nonsquare. Flipping one oriented representative is a cut switch. The norm-one subgroup of F_(p²)^× has p+1 points, with two choices per direction.

All these choices lift simultaneously to positive integral points on a single circle in the *same open octant* 0<y<x. Use rational stereographic coordinates ((1−t²)/(1+t²),2t/(1+t²)) with 0<t<√2−1. Any modular circle point has a projective parameter t, and rational parameters in a given projective residue class are dense in that interval: take numerators and denominators in the prescribed mod-p classes with denominator tending to infinity. This includes the infinite residue parameter (denominator divisible by p, numerator a unit). Since −1 is nonsquare, normalized denominators stay p-units. Clearing all rational denominators produces a common p-unit radius R. Real determinant order on that wedge is transitive, whereas the modular determinant gives the switching tournament.

### p=7: the 1-to-5 Chan–Pak read

Use representatives (0,1),(1,0),(2,2),(2,5). With these chosen signs the tournament is transitive in order 3→1→2→0 (indices 0 to 3). Among the 16 sign assignments, exactly eight produce one Hamilton path and eight produce five; flipping index 1 changes 1 to 5. The switching class really is that of a transitive four-order, not every orientation of K4. For any transitive four-order, write the signs in that order: all eight words with at most one sign change are transitive. The other eight give the strong four-vertex tournament, as checked by the four-vertex recurrence below. Overall reversal of all signs duplicates the orientation, leaving four tilings of each kind.

At p=11 the same construction gives **9,15,29** Hamilton paths with multiplicities **4,24,36** among the 64 signs. These 64 are for six projective circle directions, not the size-five metagraph tilings. Thus the equality of counts is a numerical echo; the named determinant sign is the part that transfers. This is a concrete source of Chan–Pak examples, not a proof that the missing odd counts can be filled.

```js
for(const p of [7,11]){
 const Q=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
 let V=[];for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((x*x+y*y)%p===1&&2*x<p&&(x||2*y<p))V.push([x,y]);
 const hist={};
 for(let s=0;s<(1<<V.length);s++){
   const A=V.map(([a,b],i)=>V.map(([c,d],j)=>Q.has(((a*d-b*c)*(((s>>i)^(s>>j))&1?-1:1)%p+p)%p)));
   const dp=Array.from({length:1<<V.length},()=>Array(V.length).fill(0));V.forEach((_,i)=>dp[1<<i][i]=1);
   for(let S=1;S<dp.length;S++)for(let i=0;i<V.length;i++)if(dp[S][i])for(let j=0;j<V.length;j++)if(!(S>>j&1)&&A[i][j])dp[S|1<<j][j]+=dp[S][i];
   const k=dp.at(-1).reduce((a,b)=>a+b);hist[k]=(hist[k]??0)+1;
 }
 console.log(p,V,hist);
}
```

Three separate archive links: [the exact first-25 staircase/square-sum seam](./first-25-square-sum-seam-and-beatty-degree-threshold.md), [the Gauss/Eisenstein Farey norm census](./fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md), and [the marked Collatz Pell receipts at 1440](./collatz-1440-twisted-pell-signed-exponents-mod12.md). They track, respectively, integer ports, choice of ray, and congruence transport. They are not interchangeable with circle area.

## Shared radius, arbitrary fixed dyadic precision

The two answers 1 and 5 persist under the *same* named real and dyadic comparisons. For any L≥1, simultaneously construct two ordered sets of four points in the same open octant of one common integer circle with **every point congruent to (1,0) mod 2^L**. Prescribe the mod-7 representatives above for one set, and flip just index 1 for the other. One has one Hamilton path, the other five.

Proof: in the rational parameter a/b arrange a≡0 and b≡1 mod 2^L, and impose the independently named finite or infinite projective residue parameter mod 7 by CRT on (a,b). Such a/b can be placed in any specified small real interval by taking b large in its allowed residue class. In particular each pair of corresponding named points can be placed in the same one of four disjoint ordered intervals. In the stereographic formulas, a²+b²≡1 and the numerator pair is (1,0) mod 2^L. Take a common denominator R (a product of the a²+b² works), also ≡1 mod 2^L and prime to 7. Multiplying integral coordinates by this common scaling preserves the mod-7 determinant square tests, because determinants gain the factor R². This proves the named dyadic collision. The same construction can impose any finite bank of admissible odd-prime projective parameters before clearing denominators.

This transfers the exact distinction between a dyadic wedge and a named odd-prime witness from the Collatz residue-bank work. It does not say that a full Collatz path or final arc count is determined by any one of these finite projections.
