# A delayed congruence sieve with no raw-good cylinder, but local capped density

Combine [Weil's countable cylinder localization](https://github.com/eliottcassidy2000/math/blob/8e06f5f831ec85e497f5b6190ea66daefd043d73/research/weil-erdos25-local-summability-on-survivor-support.md) with [the capped crossing-block theorem](https://github.com/eliottcassidy2000/math/blob/799943825fd4adde1bf5499536867213a85e0a23/research/hadamard-erdos25-crossing-block-dependency-color-and-large-gcd-charge.md).

**Strict example.** In the original distinct-modulus size-activated model there is a sieve whose natural survivor density is ≥1−epsilon (and all fixed-window moments have their periodic limits), but whose raw reciprocal sum of rows compatible with **every** nonempty finite congruence cylinder is infinite. In particular Weil's raw-good set G is empty, not just smaller than the survivor support. Also the common-prime fanout cannot be bounded after removing any finite core plus a sparse set of shared primes. Yet every terminal cylinder has a uniform capped-tail proof. This demonstrates the necessity of allowing a local charge beyond individual row recips in the countable disintegration approach.

## Localized capped criterion

Write E for the undelayed Haar survivor, S for the delayed integer survivor. Call a finite cylinder B cap-good if, on its normalized progression, the compatible rows can be partitioned into finite packets with summable activation-valid capped charges (or satisfy the crossing-block criterion yielding the same density). Thus on B the conditional delayed density exists and equals the periodic survivor measure conditioned on B. Let G_cap be the union of all such cylinders, or any chosen family of such cylinders that resolves E up to Haar-null mass. For finite unions, one may refine to disjoint congruence classes: the established uniform tail bound persists under restriction, with the bounded cost of normalization at the extra finite modulus. Alternatively use finite inclusion-exclusion, since the same bounded tail passes to the intersections. Then finite-prefix comparison and increasing finite unions give
    mu(E∩G_cap) ≤ lower_density(S) ≤ upper_density(S) ≤ mu(E).
If the unresolved survivor mass is zero, density follows; bounded fixed-window counts pass by the same comparison. This version is useful even when no cylinder has summable individual reciprocals.

## Construction

Split the odd primes into disjoint core and private pools, each of divergent reciprocal sum, by alternating finite packets of reciprocal mass at least one. List the core primes p_1,p_2,... . At each p_i designate its lower half of residues as accepted. The first failure of acceptance partitions a Haar-full set into countably many disjoint literal cylinders B: each is a specified residue b mod M=p_1⋯p_j, with acceptance before j and failure at j. The unpartitioned set has Haar measure zero.

Inside each terminal B, write x=My+b with 0≤b<M. Choose infinitely many globally fresh private secondary primes g_(B,k), with Σ_k1/g_(B,k)≤epsilon. All of these are disjoint from every core prime. For each k choose finitely many further globally fresh private primes q_(B,k,l) with sum_l 1/q_(B,k,l)≥M g_(B,k). This uses only a finite set of previously used primes at each stage; dovetail the countably many (B,k) stages. Each row has physical modulus
    n=M g_(B,k) q_(B,k,l),
and excludes x≡b mod M and y≡0 mod g_(B,k) q_(B,k,l). The physical activation x≥n is exactly y≥g_(B,k)q_(B,k,l). Distinct moduli are guaranteed by the globally fresh pairs and the disjoint core pool.

On B, the k-th packet lies in one class y≡0 mod g_(B,k). Therefore the entire delayed packet up to y≤Y deletes at most Y/g_(B,k), by activation. The packet charges are summable; independence is not needed for the tail argument. Within every B the delayed conditional density equals its Haar value and is at least 1−epsilon. As the terminal cylinders cover Haar-almost all of the ambient space, the cap-good criterion proves the stated global density and moment law.

## Why no raw-good cylinder exists

Let D be any nonempty finite congruence cylinder. It has positive Haar measure, hence intersects at least one terminal B. Within this B, the subsequent secondary primes and private q primes are globally fresh. Only finitely many occur in the modulus of D. All rows in sufficiently late packets of B are therefore CRT-compatible with D, because B and D are compatible and the remaining row factors are coprime to the modulus of D. But each such packet contributes at least 1 to the raw sum of actual row reciprocals:
    sum_l 1/(M g_(B,k) q_(B,k,l))≥1.
Consequently the compatible raw sum diverges on D. This includes every positive-survivor cylinder. In particular, unlike the finite-private-pool construction, no terminal B is raw-good at all.

Every core prime p_j divides infinitely many actual row moduli (already infinitely many packets in many terminals beyond j). Since Σ_j1/p_j diverges, no finite modulus plus summable sparse common prime set can remove all infinitely read core coordinates. Any partition into finite blocks still gives infinite block fanout at a remaining such prime. The argument does not claim to rule out all possible alternative density proofs.

## Three archive lenses

- [October pinned reset tails](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md) motivates fixing an actual early cylinder and bounding its entire later tail instead of assuming global independence.
- [S258 native Zeckendorf guards](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S258.md) distinguishes the actual local stopping register from the ambient classification; here the first failed prime coordinate selects a terminal address carrying a *second* packet hierarchy.
- [Erdos25 joint shared-face projections](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/erdos25_face_local_joint_projection_density_20261213.md) motivates charging mass on the real shared face, not counting each physical row as a separate density obligation.

This is a strict constructed subclass, not the assertion for arbitrary rows.
