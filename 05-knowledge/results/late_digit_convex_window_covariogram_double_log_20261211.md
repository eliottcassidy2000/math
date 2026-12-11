# Convex windows turn the late-digit double logarithm into a covariogram

The [primitive-strip coefficient](./cauchy_late_digit_double_log_explicit_primitive_strip_20261211.md) extends from Euclidean balls to every centrally symmetric convex window K in rank r≥3. At fixed volume, **ellipsoids uniquely minimize** the second coefficient that feeds the late-digit double logarithm. For a rectangular box the shape factor is exactly **1−(3/4)^r**, independent of aspect ratio. The same formula applies to anisotropic lattices in the Haar-chart model; it is not a result about pointwise counts for a prescribed lattice.

Write V=vol(K), let N_K(R) count primitive unoriented lattice directions in RK, and let t=R^r. Define the covariogram g_K(v)=vol(K∩(K+v)). Then

    Pr(N_K(R)=1) = V/(2ζ(r)) · t − b(K) · t² + O_K(t³),

    b(K) = [V² − ∫_K g_K(v) dv] / [4ζ(r)ζ(r−1)].

## Why the primitive-lift argument survives a change of shape

Use the same primitive-root disintegration as in the linked note: for v∈RK fixed as a primitive lattice direction, the projected lattice in v⊥ has covolume 1/|v| and Haar shape, with uniform independent shear when restricted to a projected primitive direction. Suppose a multiple k≥2 of that direction lifts to u∈RK. On the primitive projection, the lattice lift closest to u/k in the v direction differs from u/k by t₀v with |t₀|≤1/2. Central symmetry and convexity give

    ||u/k+t₀v||_K ≤ R/k + R/2 ≤ R.

That nearest lift is primitive in the full lattice because its projection is primitive. Therefore a projected line contributes iff the primitive projection has a lift in RK; multiples need not be counted. For a projected vector y, let L(y) be the length of the chord RK∩(y+ℝv). Conditional on y, a uniform shear hits this chord with probability min(1,L(y)/|v|); the chord center is immaterial. Multiplying by the projected primitive density |v|/(2ζ(r−1)) leaves the integral of min(|v|,L(y)).

For a convex window, the chord is an interval, so subtracting its overlap with its translate by v leaves exactly min(|v|,L(y)). Integrating over y therefore gives vol(RK)−vol(RK∩(RK+v)). Integrating the rooted expression over v with density 1/(2ζ(r)) gives b(K)t². Replacing the conditional number of contributing projected lines by the indicator of any costs O_K(|v|²R^(2r−2)): use the independent-pair bound in projected rank at least three by enclosing the window in a Euclidean ball. In projected rank two the two projected directions would have area O_K(R²), less than the quotient covolume 1/|v| for small R, so they cannot both occur. Integrating the error over v∈RK gives O_K(t³). Primitive Siegel subtracts the rooted contribution from the first moment to obtain the stated exactly-one law.

For the cyclic mark, after a root is killed the quotient covector is again uniform primitive, and the primitive projected direction furnished above costs a second uniform p^(−m). Thus the O(p^(−m)t³+p^(−2m)t²) local mark error used in the strip proof remains valid. In that same flagged Haar chart the x²L² coefficient is consequently (p−1)c D_r b(K)/2, with x=s^r and L=log_p(1/x) as before. Both arithmetic factors are unchanged; the full first-order phase still uses the new window’s actual unmarked counting law. No determinant-normalization or fixed-height result is added.

## Shape optimization and boxes

The overlap integral is

    ∫ 1_K(x) 1_K(y) 1_K(x−y) dx dy.

[Riesz rearrangement and Burchard’s equality theorem](https://annals.math.princeton.edu/articles/13260) maximize it, at fixed V, on balls, with equality only for a common ellipsoidal shape (the three equal radii are strictly admissible). Since the same centered body occurs three times, the equality cases are precisely centered ellipsoids, up to null sets. Applying a volume-preserving linear map leaves the integral unchanged.

For K=[−1,1]^r, the covariogram is ∏(2−|v_i|) on K, and its integral over K is 3^r. Therefore

    b(K) = (4^r−3^r)/(4ζ(r)ζ(r−1)).

All boxes of the same volume are linearly equivalent, which gives the stated volume-normalized factor. At r=3, the ball check uses g_B(a)=π(4+a)(2−a)²/12 for 0≤a≤1 and 4πa² da for radial measure. The difference integral is 17π²/18, recovering 17/(12ζ(3)). At p=2,r=3 the probe window [−1,1]³ gives an x²L² coefficient of 10323/(2240ζ(2)ζ(3)), using c=6/7 and D₃=93/80.

The box separates into one-dimensional overlaps, unlike the spherical window. This is a concrete parallel to the overnight 8-by-8 Nim board: a product window exposes an exact coordinate factor, while recording only the total volume loses the distinction.

## Exact checks

```js
const gx=(a,b)=>b?gx(b,a%b):a;
const reduce=(a,b)=>{const d=gx(a,b);return [a/d,b/d];};
const q=reduce(6n*93n*37n,7n*80n*8n);
if(q.join()!=="10323,2240")throw Error("box arithmetic");
const ball=reduce(4n*(18n-1n),72n); // coefficient of π²: 4∫(a³−a⁵/12)
if(ball.join()!=="17,18")throw Error("ball arithmetic");
for(let m=1n;m<=64n;m++){
 // Exact trapezoidal integration: sample 2−|x| on each linear grid panel.
 let twice=0n;for(let i=-m;i<m;i++){const abs=x=>x<0n?-x:x;twice+=4n*m-abs(i)-abs(i+1n);}
 if(twice!==6n*m*m)throw Error("cube overlap");
}
console.log({box:q.map(String),ball:ball.map(String)});
```
