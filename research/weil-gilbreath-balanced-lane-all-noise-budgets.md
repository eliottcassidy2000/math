# Noisy Gilbreath verification: all error budgets in balanced prime fibers

[Erdős's actual-prime sieve](https://github.com/eliottcassidy2000/math/blob/c25c1ec738db25554b2d6182246e2257476f1469/research/erdos-gilbreath-balanced-two-panel-rank-residue-saturation.md) realizes all even masks in every joint rank/residue fiber of the balanced eight-lane, lag-32 test. [Euclid's one-error result](https://github.com/eliottcassidy2000/abstract-structures/blob/0e55fd602e2b829f8ebb8278f68c27a8fd76b485/abstract-concepts/gilbreath-balanced-lane-one-lie-rereads.md) gives 9 adaptive and 15 fixed with rereads. The entire error/erasure curve is explicit.

Let n>=2, and assume the fiber contains zero, every weight-two mask, and only even masks. Define
```
B(2a)=na,
B(2a+1)=n(a+1)-1.
```
Then for t wrong replies and e flagged erasures, the exact read costs are **B(t+1)+t+e** adaptive and **B(2t+e+1)** fixed. The clean accepting cap is B(t+1) on the all-zero truthful transcript, even though the policy must handle errors and erasures on other transcripts. In particular the balanced actual-prime fibers cost 9/15 for one error, 17/23 for two errors, and 19/31 for three errors at e=0. These figures do not use trusted XOR queries.

## Cover proof, and a general uniform-support form

Use [the archived singleton-target multicover theorem](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/research/singleton-target-adaptive-multicover-errors-erasures.md), not disjoint-rival counting. To cover every rival k times it suffices and is necessary that each pair of sites receives at least k reads. Sort the site counts. The two smallest must sum to at least k and the second must be at least ceil(k/2). Thus the total is at least k+(n-2)ceil(k/2), attained by the smallest floor(k/2) and all others ceil(k/2). This is B. On the truthful all-zero transcript the multicover retry strategy performs no retries.

The same proof works when every r-subset is a minimal rival support and each other rival contains an r-subset. With 1<=r<=n and k>0,
```
B_r(k)=k+(n-r)ceil(k/r).
```
The smallest r counts sum to at least k and the rth is at least ceil(k/r). If k=ra+s, assign all counts a for s=0; otherwise assign a to r-s counts and a+1 to the other n-r+s. This proves both margins and shows how the pair case differs from treating two lanes as a single logical copy.

## Three archive tests and the Euler distinction

* The [Rule 30 off-grid repair bank](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/research/singleton-target-adaptive-multicover-errors-erasures.md) has seven singleton supports and a triangle on the remaining three sites. Its triangle term is precisely B_2 on three sites. It is the same proof move, not a transfer of prime statistics.
* The [coarse endpoint pair card](https://github.com/eliottcassidy2000/abstract-structures/blob/9f0a109a37c611d8771e8553eea1a82018c51d68/concepts/exact-vs-noisy-traces/gilbreath-prime-coarse-endpoint-pair-query-budget.md) supplies a *different* support system: one nonzero logical pair already exists, so it has four singleton supports and the fixed cost is 4(2t+e+1), not the eight-site B evaluated at the same error budget. Its one-error fixed cost is 12 rather than 15.
* [Littlewood's full/one-defect Euler dichotomy](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) separates two more questions. In the free full-tour code, equality to zero reduces to four logical bits of **even** weight, since the four opposite pairs agree; hence one error costs 5 adaptive or 7 fixed with named rereads. In contrast, distinguishing the full-tour code from its one-defect complement with only raw reads costs 8(t+1)+t+e adaptive or 8(2t+e+1) fixed over free tapes: every singleton is a rival to zero, so the singleton-target lower bound applies, and one can decode all eight bits by repeated reads for the upper bound. The full-tour/one-defect prime census does not yet supply that whole support; only the balanced eight-lane calculation above is asserted for every specified actual-prime fiber.
