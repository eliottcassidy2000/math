# The full order-75 three-direction cap frontier

For the original depth-three Witt test at p=5, e=2, common raw cutoff 75, independently bound both slot degrees **in all three named pair charts**, on the same polynomial. The six bounds reduce to three intrinsic directional ones. The exact minimal triples of directional caps, over **all total weights and with both tails allowed**, are
```
(76,76,76), and the three permutations of (75,77,77).
```
Equivalently, every demanded six-entry array is feasible exactly when its three effective bounds dominate one of these four triples. No additional rank computation is needed beyond the published two-slot frontier.

## Why there are only three independent caps

Let X,Y,U=X−_W Y be the three length-three Witt slots. Define d_Y to be the weighted degree when one varies X and holds Y fixed, measured in the (X,Y) chart. It is also the degree when one varies U and holds Y fixed in (U,Y). Indeed X=X(U,Y)=U+_W Y: each output Witt coordinate of index j is homogeneous of total weight p^j in the two slots together, so with the spectator Y held constant its degree in U is at most p^j. Substitution does not increase the measured slot degree. The inverse X↦X−_W Y gives the opposite inequality. Signs in the chart convention do not affect the argument. The same reasoning gives d_X (hold X fixed) and d_U (hold U fixed); at fixed U, interchanging the two possible varying slots is again translation by a fixed Witt vector, possibly after negation. The ordered (X,Y) chart has caps (d_Y,d_X). The other two charts use the other two unordered pairs of directional values. Taking the smaller of two requested bounds on each directional value gives the effective bounds.

Each pair chart permutes the local tests, because it permutes the three collapsing slots up to an invertible signed Witt change. Thus the [full original two-slot frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e82ab382310a2b360dc5fc1af1d9e9fe62eac928/sources/riemann-order75-global-cap76-exact.md) applies to every pair. It rules out any coordinate below 75. If one equals 75, both others must be at least 77; otherwise all three are at least 76. This necessity uses the full higher-tail exclusions, not just the one-tail slice.

## Both minimal types are attained

Write u=x−y, let H=(xyu)^38, and use [the weight-115 F and its chart action](https://github.com/eliottcassidy2000/abstract-structures/blob/9c707bb5cfe89b3b8ee578d06b884f4a9f666d14/abstract-concepts/witt-order75-weight115-rotated-cap-and-s3-module.md):
```
F=(xyu)^35 [2y^5 A−2x^5 B+x^4y^4 u(x+y)].
```
The chart symmetry fixes H, which has directional triple (76,76,76). For the second type set
```
P=F−yH.
```
In the (X,Y) chart, the two tail terms of F have x-slot degree at most 75. Its only x-slot degree-76 monomial is x^76 y^39, with coefficient one, and this cancels against yH. The A coefficient still exhibits x-slot degree 75. Conversely the y-slot degree-77 monomial from yH cannot cancel against F, whose slot degrees are at most 76. Thus P has original (X,Y) caps (75,77), i.e. d_Y=75, d_X=77. Under the actual signed shear t:(X,Y)↦(X−_W Y,−Y), the cited identity tF=F+3yH and invariance of H give
```
tP = F+4yH = F−yH = P  over F5.
```
This shear fixes the spectator direction Y up to sign and interchanges the other two; therefore d_U=d_X=77. Applying the chart permutations yields the other two extreme triples. All attainments concern a **single** polynomial measured in every chart. No higher-degree uniqueness is claimed.

The minimum sum of the three effective directional budgets is 228; minimizing the worst cap instead gives 76. The asymmetric witness lowers one directional cap by a unit at a cost of raising each of the other two by a unit. This is a result for the full order-75 test, unlike the [conic frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/8e1a82b98604250bdcf703828c3d5e961033e58f/concepts/coherence-vs-cost/witt-conic-asymmetric-chart-budget-pareto-frontier.md), which prices a generated algebra. Compare the [named Frobenius overlap calculation](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md), where a shared named coordinate is also needed to glue readouts, and the [Witt cap-76 orbit](https://github.com/eliottcassidy2000/abstract-structures/blob/690bdaef0136ee880681d18fcbbceb4872fa7967/abstract-concepts/witt-order75-one-tail-invariant-module-and-weight116-orbit.md), where changing the spectator instead produces a genuine budget change. Neither analogy is an arithmetic local-to-global theorem.
