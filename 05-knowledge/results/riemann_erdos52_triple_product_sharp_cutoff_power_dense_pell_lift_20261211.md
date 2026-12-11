# Every width has a triple product within O(H^(4/3)) of its cutoff

2026-12-11. The [three exact Pell sequences at the cutoff](https://github.com/eliottcassidy2000/math/commit/81180d18adfb095ab3ef81e4878cbca720d27804) and the [upper bound for widths in a thin triple-collision band](https://github.com/eliottcassidy2000/math/commit/564c196343dd9641334be066b9500ed95428f36d) have a constructive counterpart. The actual depth of the first three-way collision has a sharp power scale.

Let B_H=floor((H−2)^2/8) be the universal three-way cutoff. For every sufficiently large H, there is an explicit N≤B_H with a triple product and

    B_H−N ≤ (0.694488…+o(1)) H^(4/3).

As a consequence, the gap between the cutoff and the highest actual triple-collision translation is H^(4/3+o(1)) for a density-one set of widths (in the power-scale sense: every lower exponent 4/3−ε fails to contain a triple for almost all widths). The positive constant in the upper bound is not claimed sharp. In addition, for Y≤H≤2Y and 1≤T≤cY, the number of widths having a triple in [B_H−TH,B_H] is at least

    ≫ min(Y, T^(3/2)√Y).

This matches the previous thin-band upper bound up to a logarithm below the crossover. A sufficiently large constant times Y^(1/3) for T already gives every width.

## A Pell lattice step and a free coordinate

Choose integers A,B via

    A+B√2=(1+√2)(3+2√2)^j,    j≥0.

Both are odd and A²−2B²=−1. Let e≥0 be free and define J,d by

    J+d√2=(A+B√2)(e+√2),
    J=Ae+2B,   d=Be+A.

Thus J²−2d²=2−e², with J≡e and d≡J−1 modulo 2. If e=o(J), or e/J is smaller than a fixed small constant, the pairs

    (0,J),     ((J−1−d)/2,(J−1+d)/2),     ((J−2−e)/2,(J−2+e)/2)

are all integral offsets in [0,J] for large J. At translation N=((J−1)^2−d²)/4, their products coincide: the middle and inner offset products are N and 2N, by the norm equation. Also N=((J−2)^2−e²)/8 exactly. The same collision persists at every width H≥J; padding the interval costs at most

    B_H−N ≤ H(H−J)/4 + e²/8.

The essential feature is that at fixed Pell step A the admissible primitive widths J are an arithmetic progression rather than an exponentially sparse sequence. The free coordinate e pays the quadratic deficit, and padding pays the linear deficit.

## Every width and the constant

For a given large H, take the largest J≤H in the progression Ae+2B for a chosen step A. Then H−J<A and e≤H/A. Set u=A/H^(1/3); the last displayed inequality now gives the normalized bound f(u)=u/4+1/(8u²). Consecutive available A have ratio tending to R=3+2√2. Put a=((R+1)/(2R²))^(1/3) and choose the smallest available A≥a H^(1/3). Then u lies between a and Ra+o(1). The convex function f has equal values at a and Ra, so its maximum on that interval is f(a)+o(1)=0.69448796…+o(1). This proves the uniform construction. The thin-Pell upper count for depth H^(4/3−ε) proves the complementary density-one lower bound on the gap. The construction supplies the upper bound for every large width even when the exact-cutoff Pell test fails.

## Number of widths in thinner bands

Choose the smallest A≥4√(Y/T). The growth recurrence gives A<28√(Y/T) for our range, so J in [Y,3Y/2] has ≍√(TY) possible lattice positions. Pad each J by offsets from 0 through min(A−1,floor T), which creates disjoint groups of widths in [Y,2Y]. Because e≤2Y/A≤√(TY)/2 and H−J≤T, the normalized deficit bound is strictly below TH. This produces ≫√(TY) min(T,√(Y/T)) widths as stated. If T≥16Y^(1/3), then A≤T and the previous progression value J≤H works at every H in the range.

This is a two-scale construction for actual interval products, not a bound for arbitrary sets in the sum-product conjecture.

## Exact replay

The code tests the simple uniform choice T=ceil(16Y^(1/3)) instead of the optimized single-width constant. All products are checked as integers.

```js
function family(Y,T) {
 let A=1n,B=1n;
 while(Number(A)<4*Math.sqrt(Y/T))[A,B]=[3n*A+4n*B,2n*A+3n*B];
 return [A,B];
}
let tested=0;
for(const Y of [10_000,100_000,1_000_000,10_000_000]){
 const T=Math.ceil(16*Math.cbrt(Y)),[A,B]=family(Y,T);
 for(let h=0;h<=200;h++){
  const H=BigInt(Y+Math.floor(h*Y/200));
  const e=(H-2n*B)/A, J=A*e+2n*B, d=B*e+A;
  const N=((J-1n)**2n-d*d)/4n, cut=(H-2n)**2n/8n;
  if(J>H||e<0n||d>J-1n||e>J-2n||N<=0n||cut-N>BigInt(T)*H)throw Error("window");
  const x=(J-1n-d)/2n,y=(J-2n-e)/2n;
  const product=N*(N+J);
  if((N+x)*(N+J-1n-x)!==product||(N+y)*(N+J-2n-y)!==product)throw Error("triple collision");
  tested++;
 }
}
console.log({tested});
```
