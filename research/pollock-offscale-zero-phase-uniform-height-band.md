# A finite off-scale bank repairs the zero triple uniformly in height

The [explicit off-scale repair](https://github.com/eliottcassidy2000/math/blob/cb91ec9983c73da1c84caa8441cf16c4e7ca353e/research/pollock-common-bad-phase-offscale-seven-term-repair.md) handles normalized height 16. The same marked residue yields a finite bank and a *common positive-size phase neighborhood* that work for **every** normalized height in any compact positive interval K. This concerns the zero parent triple, not the whole torus.

Put A=3^s, m=2^a3^b A and x=N/A³. For a≥2, the linked calculation gives r/m→30 at the zero triple for the retained class Q≡5 mod 8 and common dyadic target phase zero. The square radius then satisfies Q/m²→(N/m³−18004)/4. Require the stricter
```
18006 < x/(2^a3^b)^3 < 18014.
```
It yields 1/2<Q/m²<5/2 at the limiting phase, strictly inside the positive three-square box and with the retained large core.

The multiplicative ratios 2^a3^b (a≥2, b arbitrary integral) are dense in the positive reals: the forward irrational rotation by log(2)/log(3) is dense modulo one, and b supplies the integral translates. Irrationality follows from unique prime factorization. Thus the open height intervals (18006·(2^a3^b)^3, 18014·(2^a3^b)^3) cover every positive height. Compactness selects a finite subcover of K. It can also be found by an exact rational interval enumeration if K has rational endpoints: add centers until their open intervals cover K; all endpoints are rational and termination follows from the subcover argument.

Use the highest dyadic and ternary registers of this one finite bank, as in the [common-root torus model](https://github.com/eliottcassidy2000/math/blob/2c035de497e953a56b7be9239c218f62542b176a/research/pollock-mixed-smooth-center-common-torus-certificate.md). The zero triple projects to zero at all constituent precisions; the common dyadic target phase is zero. The physical lift in each center is continuous near its limiting zero-parent image r/m=30, since the image is within a period and away from its cut. Because the bank is finite, take a *single* neighborhood of the zero triple where all these normalized selectors differ from their limiting values by a sufficiently small amount. For each N with x∈K and a parent triple in that neighborhood, use the center whose height interval contains x. The uniform radius margin (1/2,5/2) absorbs the perturbation and the finite-size terms. For s sufficiently large, Q≡5 mod 8 and the large-core square-box theorem in the linked repair supply seven distinct positive octahedra. The singleton is near 30m, outside the other six indices.

This is a constructive open cover of one persistent bad phase as height varies. It illustrates precisely which use of compactness is valid: it reduces a *proved* pointwise open covering to a finite bank. The unmet task is to prove such a covering at every parent triple and every dyadic phase.
