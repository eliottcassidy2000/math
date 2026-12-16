# A coherent pentagon can hide an entire turning moment

The archive separates the [fixed-net Neményi normal form](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md), its [pressure period obstruction](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/session285_five_web_20261112/bridges/PERIOD_FIBERS.md), and the [marked Mac Lane pentagon](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md). The existing [conductor comparison](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) keeps pressure as a separate mark. Here one more integration shows what even that mark can lose: a closed stress can carry a loop force or a *pure turning moment*. On one hole all four real closure tests (pressure, two force components, moment) can be independent, even with a global rational isothermal coordinate.

## The Airy lift and four real period reads

Use the same planar, body-force-free, harmonic-trace setup. Let h be the square of the derivative of a regular local isothermal coordinate; it is single-valued on the domain. In the fixed-net family q=h(a|z|²+bz+bar(b)bar(z)+c), with a,c real and b complex. Pass to the universal cover and put
```
 U = Re(bar(z) F(z)+G(z)),
 F'' = −h(az+bar(b))/2,       G'' = −h(bz+c)/2.
```
Use Airy conventions σxx=Uyy, σyy=Uxx, σxy=−Uxy. Then q=−4∂z² U is exactly the prescribed deviator and p=ΔU=4 Re F' is the archived pressure primitive with one free additive constant. This is a lift of stress, not a statement about global displacement compatibility or imposed boundary loads.

For a positively oriented loop define r_j=(2πi)⁻¹∮ z^j h(z) dz, j=0,1,2, and set
```
 A = −πi(a r₁+bar(b)r₀),     B =  πi(a r₂+bar(b)r₁),
 C = −πi(b r₁+c r₀),        D =  πi(b r₂+c r₁).
```
The analytic continuations add Az+B to F and Cz+D to G. Indeed a double primitive of H gains ∮(z−ζ)H(ζ)dζ, obtained by first integrating from the base point and then continuing along the loop. The lift changes by
```
  delta U = Re(A)|z|² + Re((bar(B)+C)z+D).
```
Thus the pressure closes iff Re A=0. When it closes, the remaining affine term has no effect on the stress, but is an invariant of its Airy lift around that loop. With the normal to the right of the oriented contour the two force components integrate dU_y and −dU_x, and the moment about the origin integrates d(U−xU_x−yU_y). Consequently the loop force vanishes iff bar(B)+C=0 and the loop moment is Re D. A single-valued affine gauge cannot remove these periods. All loops having all four reads zero is equivalent to a global single-valued Airy potential for an aligned stress in this family. Neither property asserts existence of a global displacement.

In coordinates b=u+iv the four real tests, up to invertible rescaling and the force-coordinate interchange, are
```
 Im(a r₁+bar(b)r₀),
 Re(a bar(r₂)+2 Re(r₁)b+c r₀),
 Im(a bar(r₂)+2 Re(r₁)b+c r₀),
 Im(b r₂+c r₁).
```
This uses r₂, which the original pressure period does not read. The hydrostatic additive constant stays free.

## Exact nondegenerate pentagon examples

Take the annulus 2<|z|<5 and f(z)=z−1/(2z²), so h=(1+z⁻³)², f has nonzero derivative, and (r₀,r₁,r₂)=(0,0,2). A regular convex pentagon with vertices on |z|=4 lies entirely in the annulus. For a=0, b=i and c=11 the amplitude R=11−2 Im z is positive on the annulus. The two routes from one vertex to the vertex two edges away (two edges counterclockwise, three clockwise) agree in pressure and net force, but their oriented difference carries **moment −2π**. This is a globally defined nondegenerate stress. At the same f, taking a=1,b=0,c=1 gives loop force 2π in the x direction and moment zero, with pressure still closing. Thus pressure, force and moment are genuinely separate marks in the same fixed net.

For the sharp one-hole rank take f' = z+(1/2)z⁻²+(i/2)z⁻³+(i/2)z⁻⁴, with its single-valued rational primitive. It has no zero on the same annulus by the triangle inequality. Squaring gives (r₀,r₁,r₂)=(1,i,i), so the four real tests become (a−v,c,−a,u+c), of rank four. Pressure closure leaves a four-dimensional stress family, as in the archived period theorem. But demanding a global Airy potential leaves only the one hydrostatic direction; no nondegenerate aligned stress in this fixed family then has a global Airy lift. This example gives a maximal rank without using several independent loops.

## Which pentagon commutes?

In [Mac Lane's original coherence condition](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf#page=9), both routes rebracket the **same four records**. In this stress model keep the ordered four path pieces. Pass between parenthesizations by flattening the pieces and rebuilding the new tree; no path is changed, and the full analytic-continuation maps on the lift compose to the same result along both reassociation routes. That pentagon closes, including force and moment. The displayed geometric two-edge and three-edge paths are **different path records**, differing by a loop of winding one, and the pure-moment example proves that projecting to common endpoints, pressure, and force does not allow them to be identified as Airy continuations. The new period is affine monodromy, not a new associator class. It extends the archive's local-to-global comparison without equating a polygon with the categorical axiom.
