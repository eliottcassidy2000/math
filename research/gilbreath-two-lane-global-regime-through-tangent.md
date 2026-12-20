# No extra lane can enter before the two-lane tangent total

[Euler's strict-concavity comparison](https://github.com/eliottcassidy2000/math/blob/4ecf5c7f98956aa7914e79f8156341382a7895a3/research/euler-gilbreath-coexistence-transversality.md) proves no reversal within the narrow certified two-lane window. An endpoint comparison against the continuum tangent extends it to the **whole interval from the first switch D_* through total deficit 2z***, for every bank size at least two. In fact every optimizer for 1<D≤2z* uses exactly two active lanes, whether equal or unequal.

Let c be the inflection, z* the unique tangent deficit, and q=Δ'. By [the finite-bank classification](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md), an optimum with at least three positive coordinates has k≥2 equal large lanes y≥c and at most one exception x∈[0,c]. If the exception is absent use x=0 and count all active lanes in k; if it is present then x>0. Endpoint-only configurations cannot have three positive coordinates in the given totality range; a saturated lane with an interior positive coordinate cannot be optimal.

For a fixed exceptional value x and fixed k, compare the candidate against the homogeneous two-lane allocation as the total U rises:
```
B(U)=Δ(x)+kΔ((U−x)/k)−2Δ(U/2).
```
From its original total D through U=2z*, this is always a feasible family with c≤(U−x)/k≤U/2≤z*. On [c,1] the marginal q decreases, so
```
B'(U)=q((U−x)/k)−q(U/2)≥0.
```
At U=2z*, [the full continuum envelope](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) makes the two-lane (z*,z*) allocation the unique global optimum up to permutation. Therefore B(2z*)<0 for every candidate with at least three positive lanes. Monotonicity gives B(D)<0, contradicting optimality of that candidate. One active lane is impossible when D>1, so the assertion follows.

Once [the certified first switch](https://github.com/eliottcassidy2000/math/blob/aabfd62afe98a1e9c994a985cf5cd0122dfacb09/research/gilbreath-first-homogeneous-switch-certified-bracket.md) is reached, Euler's centered-split comparison applies throughout this larger interval: every feasible nonzero contrast at a later total was already feasible at D_*, and its gain relative to equality strictly decreases. Thus equality is the unique optimum for D_*<D≤2z*. The strict local maximum at 2z* and compactness also extend that interval by some positive amount for each fixed bank size.

More generally, for an integer m≥2, at totals D≤m z* where the homogeneous m-active bank is feasible, every candidate with k≥m concave lanes and at least m+1 positive lanes is dominated by the homogeneous m-active bank **provided the candidate is in the finite optimizer form**. Compare up to U=m z* at fixed x,k; the same derivative argument works because (U−x)/k≤U/m, and at the tangent total the unique optimizer has m active lanes. Thus the number-of-active-lanes bound m applies to every optimizer for D≤m z*: having at least m+1 active would leave at least m concave ones. This does not assert that the homogeneous m-active allocation is itself always optimal.

The proof works by shifting two candidates in the *same marked frame*, as in [the exact height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). Using the tangent endpoint to rule out a whole interval complements the [local finite rounding law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). The [Camion–Busch count](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) gives an analogous use of a marked endpoint rather than a pooled count to constrain later configurations. This concerns the Gaussian coefficient, not prime data.
