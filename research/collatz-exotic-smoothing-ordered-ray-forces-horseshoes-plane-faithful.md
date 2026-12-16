# What exotic smoothing can and cannot see in a Collatz realization

The seminar asks to connect the exact 31/32 raw-square join boundary, horned spheres, and discrete-to-indiscrete tournament tilings. Here is a concrete realization theorem and obstruction. Neither proves Collatz.

Let T(n)=n/2 for even n and (3n+1)/2 for odd n, for positive integers. A realization is marked: f(n)=T(n) at every positive integer. Only this equality is assumed of the one-dimensional interpolation.

## 1. Every continuous marked ordered-ray interpolation creates arbitrary symbolic dynamics

On the ordered real ray, the windows I=[10,11] and J=[31,32] already force a full two-symbol subsystem for f³. Let K=[16,17] and L=[25,26]. By the actual integer endpoint values and the intermediate value theorem,
```
I maps over I and K     (endpoint images 5,17)
J maps over K           (47,16)
K maps over I and L     (8,26)
L maps over J           (38,13).
```
Thus I and J each cover both I and J at time three. They have disjoint closures. For every finite proposed itinerary, the successive preimages in the prescribed closed windows have nonempty compact intersection (prove this backwards using the cover at each step). Compactness then gives every infinite itinerary. The set of points staying in the two windows at the sampled times is a compact invariant set for f³, and the itinerary map is a continuous surjective semiconjugacy to the full one-sided shift. Surjectivity of f³ on that set follows by lifting a point to either initial window. This subsystem contains no marked integers: after three steps the four endpoints 10,11,31,32 go to 4,13,107,4 respectively, all outside I∪J. This is not a claim that the two raw-square tapes themselves produce a horseshoe.

The earlier [3/4 tournament shell](https://github.com/eliottcassidy2000/math/commit/574493c7c9daf75e75eda995d4722c0c5e6c98ad) is another low-order comparison, not the same mechanism. On the actual Collatz ray the window [3,4] covers itself (endpoints 5 and 2) and connects both ways to I through the window [6,7]: [3,4] covers [4,5], which covers [6,7], which covers both [3,4] and I; I covers [6,7]. Thus these three numerical boundaries really can live in one ordered interval-cover diagram. The [31/32 number-theoretic result](https://github.com/eliottcassidy2000/math/blob/82205518aa69a424ec2bd4e549a6bce330ba697d/research/collatz-shared-seed-exact-length-32-two-raw-square-fresh-joins.md) instead concerns two finite reverse tapes on the *same marked integer*, with strict incoming-edge and square conditions.

There are compact full shifts on arbitrarily many symbols, already at one time step. For k≥2 choose m≥2k and take the k disjoint intervals [2m+2i,2m+2i+1], 0≤i<k. The left endpoint maps to m+i and the right to 3m+3i+2. Each of those endpoint images lies strictly outside the entire span, on its respective side. Thus every interval maps over the entire span, while no marked integer belongs to the invariant subsystem. The same compactness proof gives a k-symbol shift factor on a compact invariant set, and entropy there is at least log k. In fact every chosen interval contains a fixed point, since its left endpoint moves strictly left and its right endpoint strictly right. None of these intervals contains a marked fixed point. The forced continuous recurrent points are not evidence for a positive-integer counterexample.

## 2. One extra coordinate gives a proper smooth extension with no extra bounded orbit

Choose any smooth interpolation f on R with f(n)=T(n) for positive integers and |f(x)|→∞ as |x|→∞. For example, on each unit interval between marked numbers use a smooth increasing transition in the interpolation parameter, flat at both endpoints, and on the negative half-line interpolate to x. Between successive positive integers the value stays between their T-values, whose minimum tends to infinity.

On the smooth half-plane R×[0,∞) let
```
F(x,y) = (f(x), y+y²+η(x)),
η(x) = sin²(πx) + θ(1−x),
θ(u) = exp(−1/u) for u>0, and 0 for u≤0.
```
The only zeros of η are the positive integers. The map F is proper: bounded output bounds x by properness of f, and bounds y since the second coordinate is ≥y. Its restriction to the marked boundary integers is exactly T. If an orbit starts off the marks and has y=0, its next vertical coordinate is positive. Once y≥δ>0, each step increases y by at least δ². Thus **every off-mark orbit escapes every compact set**, and no off-mark point is recurrent. Any bounded orbit, periodic orbit, or nonescaping compact orbit of F is exactly a marked integer orbit of the corresponding kind. This removes the ordered-ray obstruction with a standard smooth structure, without using an exotic one.

The construction trades one coordinate for a separation of geometry and arithmetic. On the discrete integer set, all functions are continuous. On an indiscrete unmarked quotient, distinct integer addresses are not recoverable. On the ordered ray separation alone overproduces spurious recurrence, and in the marked smooth half-plane it does not. A change of smoothing along a topological conjugacy also preserves every marked first-hit time: if H∘F=G∘H then membership of F^j(x) in a marked gate C is exactly membership of G^j(Hx) in H(C). As in the [horned-sphere exterior comparison](https://github.com/eliottcassidy2000/math/blob/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md), a change invisible to the intrinsic diagram must be measured by an *additional*, proved exterior invariant. The [two-spine tournament tiling](https://github.com/eliottcassidy2000/math/blob/51672e8aff2c723d8ffd134644ad2eae9e87feab/00-navigation/SESSION-LOG.md#mac-mini-2026-07-07-s51----the-cylinder-tiling-model-validated-winding-bit-crossing-form-recovers-zn--13918-exactly-at-n58--the-transitivity-answer-the-cocylinder-does-not-invert-the-book----both-geometries-price-transitive-order-corrq_cyl-log-h---064-066-all-aligned-costs-2-3x-the-optimum-hyp-5097) likewise distinguishes the fixed spines from the added winding data; this is a design precedent, not an equivalence to a smooth manifold.

**Proof target that remains:** construct a proper height V on the marked boundary and show that F returns below the initial height outside the known cycle, or give a smooth geometric constraint implying boundedness of every marked orbit and excluding all other marked cycles. The escaping vertical direction proves neither. It does ensure a future proof of that kind is testing the intended arithmetic orbit rather than an artifact of interpolation.
