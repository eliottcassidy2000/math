# The golden switch is the global clearance curve in the three-site penny cell

This closes the pre-golden interval left by [Shannon's global post-golden result](./shannon_rule30_penny_postgolden_exact_clearance_area_20261211.md). Euclid independently optimized the reflected straight-chain family, and Euler independently obtained the full pre-golden lower bound by another endpoint reduction. Here the competitor may have unequal slants, a bent subdivided chain, or its two chain links in different angular sectors. The scope is the standard three-site, two-shift translation cell of the (2,1,1) subdivided honeycomb, not larger periods.

Let g≥1 be the required minimum nonedge distance, with prescribed unit contacts, and φ=(1+√5)/2. The exact area infimum is
```
D(g) = sqrt(4g²−1) + (g/2) sqrt(4−g²),   1 ≤ g ≤ φ;
D(g) = g sqrt(1−g²/4)(2g²−1),             φ ≤ g ≤ √3.
```
No realization has g>√3: at a degree-three vertex two unit neighbors have angular separation at most 120 degrees and are not adjacent. At g=1 the area infimum is not attained faithfully. For 1<g<√3 the same infimum is approached by rational realizations by constructing with a slightly larger g first and using density of rational unit vectors. At g=√3 equality of the three neighbor gaps forces 120 degrees, impossible between two rational unit vectors because their determinant would be √3/2. The real optimum still exists there.

## Two independent chain links, same necessary constraints

Place the initial branch site at zero. The two direct edge vectors from it to shifted copies of the terminal branch site are unit; rotate their shorter angular sector to be centered at the negative horizontal axis, writing them as (−a,±b), with a=cos α, b=sin α, 0<α≤π/2. Let u,z be the two consecutive unit links along the subdivided chain, so the endpoint is u+z. The two periods are the two direct edge vectors minus u+z, hence the cell area is exactly
```
2b |a+u_x+z_x|.
```
At the terminal branch site all three relevant directions are the negatives of the two direct directions and of z. Thus the same fan restrictions apply separately to u and z at the initial and terminal branch sites.

Put q=g², θ=arcsin(g/2), B=π−2θ, k=(q−1)/4. The two direct neighbors are nonadjacent, so α≥θ. A chain direction can lie in the wide sector, within B−α of the positive horizontal axis, or in the short sector, within α−2θ of the negative horizontal axis when α≥2θ. Every link's other endpoint translated by the period difference (0,2b) gives a noncontact; taking the shorter of the two signs implies |u_y|,|z_y|≤b−k/b. The two choices apply to each link independently, so no collinearity or reflection of these links is being assumed.

Mixed sectors are impossible. They require α≥2θ≥π/3 and θ≥π/6, so a≤1/2. The wide-sector angle to the positive axis is at most π−4θ≤π/3; the short-sector angle to the negative axis is at most π/2−2θ≤π/6. The sum of the two horizontal components lies in [−1/2, 1−√3/2]. The area is then at most 2, below the universal lower bound 3√3/2 for three periodic diameter-one disk centers (see the self-contained triangulation argument in the [first-order note](./gauss_rule30_penny_honeycomb_clearance_density_20261211.md)).

## The pre-golden wide-sector case

Suppose 1≤g≤φ. If both links are wide-sector, the absolute value in the area expression is redundant. The two independent bounds on each vertical component give a lower area function of α: use the smaller of the vertical cap b−k/b and the angle cap sin(B−α) to bound each horizontal component. At α=θ the vertical cap is 1/(2g) and is the smaller one, since q(3−q)≥1. The caps cross once before α reaches min(B,π/2), the vertical cap increasing and the angular cap decreasing.

On the vertical branch the lower area function is
```
2 sqrt(t(1−t)) + 4 sqrt(−t²+(1+2k)t−k²),   t=b²,
```
concave because the square root is increasing and concave. On the angular branch it is
```
sin(2α) + 2 sin B + 2 sin(2α−B).
```
This is concave on that branch: the switch occurs at or beyond B/2, since at B/2 the vertical cap does not exceed the angular one, and both displayed sine arguments then lie between 0 and π. Thus compare only the initial endpoint, switch, and terminal endpoint.

Let S=√[q(4−q)] and Z=√(17−4q−4/q). The area at the initial endpoint is √(4q−1)+S/2. The caps' intersection has t=(3+Z)/8: the unsquared equality is (1+cos B)t−k=sin B√[t(1−t)], and the plus root is fixed by continuity at q=1. At this crossing the area is qZ(Z+3)/(4S). One cancellation makes the comparison simple:
```
sqrt(4q−1) S = qZ.
```
Hence the crossing is no better exactly when W=9−2q−4/q is at least Z. Both are positive on the interval, and
```
q²(W²−Z²)=4(q−1)(q−4)(q²−3q+1) ≥0.
```
This is the golden sign factor; no discarded square root changes its sign.

The terminal endpoint area is 2S for q≤2 and (q/2+1)S for q≥2. The first exceeds the initial endpoint by squaring the equivalent comparison (3/2)S≥√(4q−1), since −9q²+20q+4>0 on [1,2]. The second comparison is (q+1)(4−q)≥2Z. Its difference is concave on [2,φ²]: its second derivative is at most −2+1/√5+8/(5√5)<0, using Z≥√5. Its endpoints are 6−2√7 and 5−2√5, both positive.

## The pre-golden short-sector case

If both links are in the short sector, then 2θ≤α≤π/2, possible only for q≤2. The area is at least
```
2 sin α [2 cos(α−2θ)−cos α]
= 2 sin 2θ+2 sin(2α−2θ)−sin 2α.
```
It is concave: 2α−2θ lies between π/3 and 2π/3, so the negative curvature of its middle term dominates the last term. The endpoints α=2θ and α=π/2 give (q/2+1)S and 2S. These are both ≥ the initial wide-sector value on [1,2]; for the first, (q+1)(4−q)≥6≥2Z. This completes the universal standard-cell lower bound for the pre-golden part.

## Feasibility and the two branches

For 1<g≤φ, take b=g/2, e=1/(2g), a=√(1−b²), c=√(1−e²) and chain links (c,e),(c,e), as in the [tilted packing](./gauss_rule30_penny_honeycomb_clearance_density_20261211.md). In the column model the elementary noncontacts have distances g. A skipped a+c pair has closest relative height b−e and squared distance 3/2+2ac≥q: for q>3/2, squaring gives the sign (q+1)(−q²+3q−1)≥0, while for q≤3/2 the inequality is immediate. A c+c gap or any longer gap has horizontal separation at least 2c≥g. Thus the displayed determinant is feasible all the way to φ, not merely near one.

For φ≤g≤√3, use Euler's construction with α=θ and chain angle π−3θ. The skipped-column distance is exactly g, and the nearest noncontact across a chain gap is no shorter since 4be=3q−q²≤1. The same-column gap is g; farther gaps cannot compete. The global lower bound there is Shannon's result, also directly obtained here from the wide-sector angular branch: compare α=θ and α=B by concavity, whose difference is sin(2θ)(1+2cos(2θ))≥0. At the common endpoint the two constructions coincide.

## Rational attainment changes at the golden switch

On the entire pre-golden branch **no exact minimizing cell is rational**, even after an arbitrary rigid motion. For 1<g<φ the endpoint comparisons above are strict off α=θ; at φ the switch is at α=θ itself. Equality thus requires b=g/2 and each chain link to have |u_y|=1/(2g) and horizontal component c=√(1−1/(4g²)). If the packing has rational coordinates, the squared length q of the period difference D=(0,2b) is rational. The determinant of the rational unit slants forces S=√[q(4−q)] rational. The determinant of D with a chain link forces T=√(4q−1) rational. These statements use rotational invariants, so they do not assume that the bisector is a rational horizontal direction.

Eliminate q=(T²+1)/4. The necessary equation is
```
(4S)² = (T²+1)(15−T²).
```
Write T=m/n in lowest terms. Clearing denominators makes (m²+n²)(15n²−m²) an integer square. But modulo 16 this product is −(m²+n²)². If one of m,n is odd and the other even this is 7 or 15; if both are odd it is 12. None is a square modulo 16. This is a local obstruction to an attained rational optimum, not to rational approximating packings.

On the strictly post-golden branch the criterion is exactly reversed in character: rational minimizing cells **do** exist at a dense set of clearances. More precisely a rational minimum exists if and only if q and S are both rational. Necessity again follows from the two slants. For sufficiency, rotate one direct unit vector to (1,0). The other direct vector is now rational because cos(2α)=1−q/2 and sin(2α)=S/2 are rational. The chain directions have angles ±(π−3α) before this rotation. Relative to the direct ray at π−α, their angles are −2α and 4α modulo 2π, so both permissible signs give rational unit coordinates. This furnishes a rational minimizer, straight or bent. In particular rational t=tan α in the post-golden window parametrizes a dense set via q=4t²/(1+t²); t=3/2 gives g=6/√13. Neither endpoint φ nor √3 satisfies the criterion. Thus the golden switch is also a transition in exact arithmetic realizability.

## Endpoint checks

```js
let checks=0;
const phi=(1+Math.sqrt(5))/2;
for(let i=0;i<=20000;i++){
 const g=1+(phi-1)*i/20000,q=g*g,Z=Math.sqrt(17-4*q-4/q),W=9-2*q-4/q;
 const S=Math.sqrt(q*(4-q)),first=Math.sqrt(4*q-1)+S/2;
 const sw=q*Z*(Z+3)/(4*S),end=q<=2?2*S:(q/2+1)*S;
 if(Math.abs(q*q*(W*W-Z*Z)-4*(q-1)*(q-4)*(q*q-3*q+1))>1e-9)throw Error("factor");
 if(sw+1e-11<first||end+1e-11<first)throw Error("global endpoints");
 if(q<=2&&(q/2+1)*S+1e-11<first)throw Error("short-sector endpoint");
 checks+=3;
}
console.log({checks});
```
