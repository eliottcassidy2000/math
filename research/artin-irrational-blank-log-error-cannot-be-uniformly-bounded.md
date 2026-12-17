# The irrational first-blank count cannot have bounded discrepancy at κ=8

Consider the exact optimized integer quotas in the [two-regressor √x shared-offset model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b00289114e64a027afbf6c8e0becbca568a67ec6/research/artin-irrational-blank-phase-exact-transition-densities.md), with λ=(2+√3)/B+κ/B² and continuous sites. At κ=8 the one-blank frequency is exactly
```
p=(1475−835√3)/92.
```
For **every** fixed arithmetic progression B=b+qj, its exact cumulative discrepancy from Np is unbounded in absolute value as N varies, whatever the tie rule. Thus the [logarithmic upper error](https://github.com/eliottcassidy2000/math/blob/dfcfbc455f9f4666305b2ff7a51aac46f8ae30bb/research/artin-irrational-blank-count-logarithmic-finite-discrepancy.md) cannot be replaced by O(1); no matching logarithmic lower rate is asserted.

More generally, the same unboundedness holds on any interior transition ramp whose higher-quota frequency p does not lie in Z+qα Z, where α=(3−√3)/2. Consequently it holds for all interior κ outside a countable set. This argument does not decide boundedness at the exceptional κ for the exact finite optimizers.

## Transfer from a finite optimizer to interval discrepancy

In the limiting phase model, the comparison between the two quotients is continuous on the circle. On the two arcs between its maximum and minimum it is strictly monotone, in opposite directions. A strict interior sublevel set therefore forms **one circular interval** (even if it crosses the coordinate seam), of length p. The actual finite comparison differs from its limiting sign only within O_κ(1/B) of its endpoints, by the uniform critical-quadratic expansion in the cited result.

Suppose the actual count along one fixed progression had uniformly bounded prefix discrepancy C. Subtracting two prefixes then bounds the discrepancy of every later block of length N by 2C. Fix N and a phase v whose first N rotation points avoid the endpoints. Starting arbitrarily late along that same progression, the quadratic irrational rotation gives phases arbitrarily close to v; the finite error tends to zero. Hence for one such late block every actual decision agrees with the N-point limiting word starting at v. Thus every such v,N must have limiting interval discrepancy at most 2C. This is incompatible with [Kesten's bounded-remainder theorem](https://doi.org/10.4064/aa-12-2-193-212) unless p∈Z+qα Z. The rule at actual ties cannot affect the argument because the copied finite block stays a positive distance from the boundaries.

At κ=8, inserting the exact values of β,γ and the quota phase from the density proof gives the displayed p (an exact field computation, not decimal comparison). The coefficient of √3 in any element of Z+qα Z equals an integer multiple of −q/2. The coefficient −835/92 is not even a half-integer, so the membership test fails for every q≥1.

The mechanisms are the marked phase interval rather than its mean alone, the shrinking true-versus-surrogate error band, and late finite block copying rather than an infinite identification of exact and limiting sequences. This is a scalar calibration limitation, not a resonance-grid or arithmetic correlation claim.
