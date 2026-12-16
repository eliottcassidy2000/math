# Joint Airy–displacement descent has a sharp two-loop certificate

This combines the [rotation/displacement period test](https://github.com/eliottcassidy2000/math/blob/316ec9626ce184203a74ea242819e30011e043ad/research/nemenyi-pressure-rotation-displacement-three-descent-tests.md), [Gauss's tetrahedral Airy period](https://github.com/eliottcassidy2000/math/blob/5e0d02df9bbb800aefc4a0cbb02639e5338d56ad/research/gauss-nemenyi-mac-lane-global-airy-skew-period.md), and [Shannon's simultaneous-kernel equations](https://github.com/eliottcassidy2000/abstract-structures/blob/27099f02e804a071a068ec2cc165c8acc278890d/marked-pentagon-transport/nemenyi-airy-displacement-incomparable.md). Scope: connected planar domain, globally defined nonvanishing holomorphic chart factor h, the fixed-net five-constant stress model, and homogeneous isotropic positive constitutive constants. Dimensions count stress parameters, not gauges of potentials. In particular the hydrostatic pressure constant always survives.

For each loop γ let (J,I,K) be the periods of (1,z,z²)h dz. Use real parameters a,c and complex b, with amplitude a|z|²+bz+b̄z̄+c. The joint conditions, derived in the linked simultaneous-kernel calculation, are
```
M=aI+b̄J=0        P=aK+b̄I=0        Q=bI+cJ=0        Re T=Re(bK+cI)=0.
```
Write D for the dimension of the displacement-admitting stress space and B for the dimension admitting both Airy and displacement. The exact pairs (D,B) are
```
(1,1), (2,1), (2,2), (4,2), (4,3), (5,5).
```
Thus 3, which is impossible for displacement alone, returns when both objects are demanded. Dimension 4 disappears.

## The complete joint kernel

1. **Some J is nonzero.** On a chosen such loop put u=I/J. The equations M=Q=0 force b=−a ū and c=a|u|². If a≠0, P=0 forces K=u²J on that loop; on every other loop M=P=0 force I=uJ and K=u²J, even when its J vanishes. These relations also force Q=T=0 identically. Thus B=2 precisely when all moment triples lie on the *same* complex line J(1,u,u²), and B=1 otherwise. In the two-dimensional case the nonhydrostatic amplitude is a|z−u|². Equivalently the complex symmetric moment matrices [[J,I],[I,K]] must share one normalized rank-one ray (each matrix has scalar J). Under an origin change z↦z−w, u↦u−w, as a marked point should. Since the chosen loop already leaves at most one nonhydrostatic real parameter, one additional loop suffices to certify the intersection.

2. **All J vanish, but some I is nonzero.** The joint equations first force a=b=0, then c Re I=0 on every loop. Hence B=2 if all first moments I are purely imaginary, and B=1 otherwise. Displacement alone has D=2: after a=0 the translation on a loop with I≠0 is a nonzero constant times b̄, since the two coefficients have unequal magnitudes, and c is never read. One loop suffices: choose a loop with Re I≠0 if there is one.

3. **All J,I vanish, but some K is nonzero.** Displacement imposes only a=0, so D=4. Airy adds the real equation Re(bK)=0 for each loop. If the K values span a real subspace of dimension r in C, then B=4−r, with r=1 or 2. A single nonzero K gives B=3; two nonparallel K values are necessary and sufficient for B=2.

4. **All three periods vanish.** D=B=5; the empty list of equations certifies the full kernel once the period bank is known to vanish.

For case 1, D is at most 2 by the nonzero-J rotation test followed by its independent c coefficient in the translation test. Thus the pair list is exhaustive. To realize (1,1), (2,1), (2,2), (4,3), (5,5) on the round annulus 1<|z|<2, use respectively h=z⁻¹+(i/2)z⁻³, z⁻¹, z⁻², z⁻³, 1. The first h has no zero there, forces b=0 by rotation, then a=c=0 by the nonparallel translation terms. For (4,2), use two holes and prescribe the triples (0,0,1),(0,0,i). More generally any finite list of complex triples can be realized: for distinct hole centers wⱼ use a Laurent principal part Aⱼ/(z−wⱼ)+Bⱼ/(z−wⱼ)²+Cⱼ/(z−wⱼ)³. Its three residues are Aⱼ, wⱼAⱼ+Bⱼ, wⱼ²Aⱼ+2wⱼBⱼ+Cⱼ, an invertible triangular system. Work in a large disk minus disjoint small closed disks about the centers. The sum is bounded on its closure, so adding a sufficiently large constant produces a nonvanishing h without changing any period.

This proves the *sharp two-loop certificate*: in each fixed period bank at most two homology loops cut out exactly the same joint stress space as the entire bank. It is an existential certificate selected from the period data, not a claim that two arbitrarily predetermined measurements infer an unknown bank. The two-hole example proves optimality even if the single test may be any loop, including arbitrary windings: it gives just one real equation in b.

## Separate the two global objects by varying the material instead of the net

Write translation, up to its nonzero normalization, as λP+Q̄ with λ=1+2α/β>1. Two distinct ratios λ give simultaneous displacement exactly when M=P=Q=0, by subtraction, and then displacement works at every positive ratio. The only remaining Airy datum is the real constant period Re T. Consequently all joints can also be certified by a two-material comparison plus that one type of scalar read, applied to the same two witness loops. The annulus h=z⁻³, a=0, b=i, c=5 has global displacement for *every* ratio but nonzero constant Airy period. Positive amplitude alone cannot close the final seam.

## Why the gluing comparison needs a mark

In case 1 each hole can separately permit a nonhydrostatic family while two holes permit only hydrostatic stress: prescribe (1,0,0) and (1,1,1). Each has rank one and all separate numerical signatures match. Their marked normalized points 0 and 1 disagree. This is the exact common-mark test behind the pentagon analogy, not a failure of Mac Lane coherence. In case 3 even the first two raw moments vanish on both holes; it is the relative real phase of the highest period that matters.

Three older archive moves used here:
- [Prime-power Vandermonde one-unit defect](https://github.com/eliottcassidy2000/math/blob/e89af5ec9fe113a652735599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md): the hole realization uses the triangular local jet gauge before comparison. Quotienting the coordinate choice leaves the shared point criterion, not just a per-hole rank.
- [Dyadic marked-clock Smith defect](https://github.com/eliottcassidy2000/math/blob/eed957ff3c94dde33acc5c89646b84591598d1fc/05-knowledge/results/hardy_dyadic_marked_clock_minimum_glued_smith_20261211.md): identical return predicates can conceal different comparison data. Here the two-hole bank with matching per-hole ranks and different normalized points makes the analogous failure exact over C.
- [Rule 30 physical fold seam](https://github.com/eliottcassidy2000/math/blob/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7/05-knowledge/results/shannon_rule30_square_fold_seam_pin_67_20261211.md): an extra comparison is useful only across the surviving ambiguity. In case 3 the second loop must have a nonparallel highest moment; repeating the same direction provides no information.
