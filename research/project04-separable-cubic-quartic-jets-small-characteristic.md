# Separable cubic/quartic pencil jets in characteristics 2 and 3

This continues the [exact cubic/quartic characteristic-zero schedules](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dcd467c3c26d472cf700a68866442ef53c6cc8fe/sources/project04-incomparable-cubic-quartic-exact-jet-schedules.md) and the [common-Frobenius scaling rule](https://github.com/eliottcassidy2000/math/blob/45575e79ebf9e5a6e75517a0d35838ca817dea7c/research/project04-frobenius-thickness-quadratic-odd-pencil-jets.md). Take algebraically closed constants in characteristic p>0, moving degree d divisible by 12, and promised indices d/3 and d/4. Require the underlying pencil to be separable, hence both reduced monic irreducible polynomials P,Q of degrees 3,4 are separable.

Write d/12=p^s c with p∤c. A raw jet of length h has effective length ceil(h/p^s) at that same point. Strip the common Frobenius by the coefficient-wise valuation formula, then the c-th power by injectivity on monic formal series. Thus it suffices to decide when P⁴ and Q³ agree at the effective jets. The exact collision schedules are:
```
p=2: all schedules of total effective thickness ≤3;
p=3: all schedules of total effective thickness ≤2;
p>3: the subprofiles of (4), (3,2), and (2,1,1).
```
The first two lines use separability, not a good-prime analogy.

## Characteristics 2 and 3

In characteristic 2, the normalized z-infinity expansion of P⁴ only uses powers of z^(-4). Its unique monic cube root, in the effective jet ring, retains this support (match coefficients, with 3 a unit). So the z³,z²,z coefficients of Q vanish modulo the effective base polynomial Δ. They have t-degrees at most 1,2,3. If H=deg Δ≥4, Q=z⁴+A(t) globally and is inseparable, impossible. Conversely for H≤3, put P=z³+rad(Δ), irreducible by a simple zero and separable. If some effective multiplicity is one, use Q=z⁴+Δ z+Δ, Eisenstein there. Otherwise the schedule is one point a of thickness 2 or 3; use Q=z⁴+(t−a)³z+(t−a)³, whose single Newton slope has denominator 4. Both choices are separable and all requested jets give P⁴≡Q³≡z^12.

In characteristic 3, the normalized expansion of Q³ only uses powers of z^(-3). Its unique monic fourth root forces the z²,z coefficients of P to vanish modulo Δ. For H≥3 they vanish globally, contradicting separability. When H≤2, take Q=z⁴+rad(Δ) and P=z³+Δ z+Δ. The simple-zero case is Eisenstein; at a single length-two point the cubic has Newton slope of denominator 3. The two polynomials are separable and again the required effective jets agree.

## Larger characteristics without the characteristic-zero rigidity argument

For p>3 the Laurent conditions from the original cubic/quartic proof remain valid, as do the coefficient bounds and depression by the common centroid. For H≥5 the quartic is forced to be the polynomial part T. At each marked point both A and B of the depressed cubic must vanish. A cannot be identically zero because T would have a factor z; B cannot be zero because P would. Thus at most two points are marked. At a thickness ≥4 one needs ord A≥2: otherwise AB forces ord B≥3 and 9B²−2A³ has order exactly 3, a contradiction. Such a point is alone, and AB gives thickness at most 5; at 5 the pure orders 2 and 3 make P split after scaling z. If two points both have thickness ≥3, the simple roots of A force B to have order at least two at each, exceeding degree 3. This recovers exactly the original upper profiles without using rigidity of a differential equation in positive characteristic. Their examples work over the larger characteristics; in the (4) example replace the terminal +t⁴ by +c₁t⁴ with c₁≠0 and c₁≠−2/9, to keep the linear-in-s primitive quartic irreducible even at p=11. Plane normalization and separable Eisenstein covers realize the index powers, as in the quadratic/odd comparison.

## Exact probe volumes

Let f=e+2t count labeled erasures/substitutions, k=N−f>0, and u=p^s. For p=2 or 3 let L=3 or 2 respectively. The k smallest effective lengths must sum to more than L, which gives exact raw volume
```
N+u(B−k + f (ceil(B/k)−1)),       B=max(k,L+1).
```
For p>3 the exact raw volumes for k=1,2,3 and k≥4 are, respectively,
```
N(4u+1);
min(1+(N−1)(3u+1),N(2u+1));
N+(N−1)u;
N.
```
These follow by minimizing the sorted schedule after the worst possible deletions, using raw length u(a−1)+1 for effective a. At d=12, with four probes and one wrong whole report, the exact costs are **8 in characteristic 2, 7 in characteristic 3, and 12 in characteristic zero or p>3**. The cheaper small-characteristic costs rely on the separable-pencil promise; they do not identify raw higher-precision rings across characteristics.
