# Proportional Pollock centers cannot repair the finite-chart density loss

Extend [Euler's fixed-offset height-volume obstruction](https://github.com/eliottcassidy2000/each-problem/commit/465b83ecf73b8abf68a1a3f0bd2ea3b5157bc2a3) and [Hadamard's congruence-surjective staggered chart](https://github.com/eliottcassidy2000/math/commit/ed888b3a1cd7729daacb860530076570173e77db). We consider any deterministic chart indexed by its **smaller** pair center D. The larger center is E(D)≥D and the fixed singleton index in centered coordinates is U(D)≥1. Suppose E(D)/D→r≥1 and U(D)/D→s≥0. Bounded additive shifts, and integer rounding, are allowed.

With f(x)=(x³−x)/6 the chart is

    N = 2f(D)+2f(E)+f(U)+D a²+E b²,
    0≤a<D, 0≤b<E,

because pairs f(D+a)+f(D−a) give exactly 2f(D)+D a². Discarding signs of offsets loses no represented values. The upper density of its distinct outputs is at most the exact height-volume constant

    c(r,s) = r ∫_[0,1]² [1+r³+s³/2+3x²+3r³ y²]^(-1) dx dy.

For all r≥1, s≥0 one has c(r,s)≤c(1,0)<1/3. If the singleton is at least as large as the smaller center in the limit (s≥1), then c(r,s)≤c(1,1)<1/4. Thus **three** charts of the first kind, or **four** of the second kind, cannot cover the positive integers even with arbitrary proportional separations. This does not bound the unrestricted five-tetrahedral sum or a chart with more than one independently varying center.

## Height conversion and the exact extremal inequality

For the volume formula, count triples (D,a,b) with N≤X. D=O(X^(1/3)), and E(D)=O(D) past any initial finite exception. The part with D≤δ X^(1/3) contributes O(δ³X)+O(1). Elsewhere scale by X^(1/3), where convergence of the two ratios is uniform; the cubic sublevel region has boundary of volume zero. Substitute a=Dx, b=rDy in the limiting integral to obtain the displayed c. The distinct-output count can be smaller, not larger, than the triple count.

By monotonicity in s, it suffices to treat s=0 and s=1. Write A=1+3x², B=1+3y², C=s³/2, so 0≤C≤1/2. Compare the paired average of r/(A+r³B+C) and r/(B+r³A+C) with 1/(A+B+C), the integrand at r=1. For r≥4/3, each unpaired integrand decreases with r, since its derivative has the sign of A+C−2r³B≤4.5−2(4/3)³<0. Thus it remains to check 1≤r≤4/3.

Let S=A+B≥2. The numerator obtained by subtracting the symmetrized fraction from 1/(S+C) and clearing the positive denominator is

    (r−1){r(1+r−r²) S² + C S(−r³+r²+r−2) − 2 C²}
       + 2(r³−1)² AB.

In this interval the brace is at least (5/9)S²−(17/27)S−1/2>0. Indeed r(1+r−r²)≥5/9, and the second cubic is decreasing from r=1 to r=4/3, where it is −34/27. The quadratic lower bound is increasing for S≥2 and positive at 2. This proves the desired comparison by integrating, and it is strict whenever r>1.

## A small rational certificate

Euler's cited proof already certifies c(1,1)<1/4. For c(1,0) the two first derivatives of 1/(2+3x²+3y²) have absolute value <1/2; for example at y=0 the x derivative peaks at x=√2/3. The midpoint grid at width 1/32 has absolute error ≤1/64. The exact upward-rounded grid sum below is <3/10, hence the integral is <3/10+1/64<1/3.

```js
const n=32n, s=1000000n;
let sum=0n;
for(let i=0n;i<n;i++)for(let j=0n;j<n;j++){
  const d=8n*n*n+3n*((2n*i+1n)**2n+(2n*j+1n)**2n);
  const a=4n*n*n*s;
  sum+=(a+d-1n)/d;
}
if(10n*sum>=3n*n*n*s) throw Error("grid sum too large");
```

The comparison uses the same smaller center for every chart. Reindexing by the larger center and then assigning multiple smaller centers to a single value is a genuinely different family, not a change of notation which the proof overlooks.
