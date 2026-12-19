# A directed-cycle test solves all pendant corrections in the short range

Extend the parallel two-neighbor rotation arguments of [Heraclitus](https://github.com/eliottcassidy2000/math/blob/f02c07c3fbe4d43f61291d15658bf7d51ae44e7e/research/heraclitus-asymmetric-pendant-reset-rotation.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/bc3d3679f172b387d244d46e2e3b0d330495272f/research/hardy-phase-reset-asymmetric-two-neighbor-hole.md). Let a bicyclic core have vertex-label semigroup S with least positive element s, and attach a pendant of labels p,q to an arbitrary core vertex. Put L=pq. For any d≥0 with p+d<min(s,L), a correction of overhead at most p−1+d exists **if and only if** the following directed graph contains a cycle, allowing self-loops:
```
vertices 0,...,d;     i→j if L+i−j belongs to S.
```
Thus one needs the shortest interval that contains a directed return, not just the two nearest lengths on either side of L. An optimal short multiplier can always be taken with zero-one coefficients after removing the forced factor [p].

## Lower bound

[Fermat's short-range lemma](https://github.com/eliottcassidy2000/math/blob/fb716dd6e1c29984817edeb27e5583d8fc1ea42d/research/phase-reset-pendant-short-corrections-semigroup-distance.md) forces any candidate of that degree to have the form [p]D with D≥0. Its output is (1−z^L)A D, with A(0)=1 and support contained in S. Write u_i=[z^i]D. At degree L+i for any support index i, the shifted part contributes exactly −u_i because i≤d<s. Nonnegativity forces at least one positive summand in the unshifted part; thus some j in the support has A_(L+i−j)>0. This is an outgoing arc in the stated graph. A finite nonempty directed support with an outgoing arc everywhere contains a directed cycle.

## Upper bound

Take a simple directed cycle and put D(z)=Σ z^i over its vertices. Since every cycle vertex is an origin and a destination once,
```
(1−z^L)D = Σ_(i→j in cycle) z^j (1−z^(L+i−j)).
```
After dividing by 1−z and multiplying by the core root polynomial, every term is nonnegative by the [box semigroup theorem](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md). The attachment factor [p] evaluated at the core vertex's stride is also nonnegative, so this realizes the correction. This holds for every cycle, not only cycles induced by consecutive lengths.

## Strict improvement over using the nearest pair

Take K4 minus an edge with core labels 23,27,43,47, pendant p=2,q=17, so L=34. Nearest lengths are 27 and 43, giving steps +7 and −9 and rotation span 15 if used alone. In width 11 one also sees 23 (step +11), and the cycle
```
0 → 11 → 2 → 9 → 0
```
uses +11,−9,+7,−9. No interval [0,10] has a cycle, since there the only steps are +7,−9, which require span 15 by the two-step rotation bound. As 2+11<23, the exact overhead is 12, attained by (1+z)(1+z²+z⁹+z¹¹). This shows that including a farther permitted length can *reduce* the optimal overhead. For general semigroups outside the short range, the forced-factor lower bound need not apply.
