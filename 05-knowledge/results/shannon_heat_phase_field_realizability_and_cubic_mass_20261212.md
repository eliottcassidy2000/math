# Realizing every real odd cyclotomic phase field, with a sharp conductor-13 price

This complements [Heraclitus's exact phase field and dyadic mass](https://github.com/eliottcassidy2000/math/commit/15daefb1e0e6b6e4523d725b19895288d887bc16). The question here is what fields can occur for **actual regular replacement blocks** in the sparse tournament heat law, not just for formal products of cyclotomic factors. Both the size-divisibility weights and the common growing filter must be respected.

## Every real odd cyclotomic subfield occurs

Fix odd D≥3 and a subgroup H of (Z/DZ)^× containing −1. For each signed class in H/{±1}, take its unique odd representative t between 1 and D−1. Let G be the lcm of these t. Thus G is odd and coprime to D. If G>1, use one growing family of regular blocks of size G. For each marked t use t fixed blocks of size d_t=D G/t. Distinct t give distinct fixed sizes, none equal to G. Every required block is realizable by an odd cyclic tournament, and the growing family can grow while its total size is o(board size).

Choose dyadic depths with inverse phase a=1 modulo the lcm of all original sizes; infinitely many exist since that lcm is odd. Every d_t then reduces to conductor D: gcd(d_t,G)=G/t. Its signed phase is G/gcd(d_t,G)=t, and its total visible weight is d_t·t=D G. Hence the normalized first shell has one positive equal weight on exactly the signed subgroup H/{±1}. A multiplier preserves that subset precisely when it belongs to H. By the exact first-shell multiplicative inverse, the amplitude field is Q(zeta_D)^H. The mark uses visible fixed mass D G·|H|/2. This is an explicit realization with one common growing filter; it is not a universal optimal cost claim.

In particular the prime-support graph for fixed-only marks is not a restriction on the full heat model. Growing blocks can erase just the part of a conductor needed to create several signed phases on one and the same reduced conductor.

## Sharp example: the real cubic field of conductor 13 costs exactly 130

Let H_13={±1,±5} in (Z/13Z)^×, using 5²≡−1. Then the degree-three subfield K=Q(zeta_13)^H_13 is realized with a growing family of size 5, one fixed block of size 65 and five fixed blocks of size 13. The two visible conductor-13 phases are 1 and 5, each carrying weight 65. Its base-two clock has period exactly three, since 2,4 are not in H_13 and 2³=−5 mod 13. The dyadic valuation of the exact amplitude is −130.

**Lower bound, allowing arbitrary odd original sizes and any growing filter.** If the field is K, the lcm of used reduced conductors is divisible by 13, since K is ramified at 13. At least one used reduced conductor k is a multiple of 13. Its stabilizer action on phases is the full preimage of H_13 in (Z/kZ)^×: the stabilizer for the whole lcm fixes exactly K, and reduction between the respective unit groups is surjective. Each occupied phase orbit at k therefore has phi(k)/6 equal positive weights. A single positive weight is at least k, since original block sizes are multiples of their reduced conductor.
- If k≥65, its signed orbit has at least two elements, giving mass at least 130.
- If k=39, its signed orbit has four elements, giving mass at least 156.
- For k=13 and mass below 130, an occupied pair of phases would have equal weight below 65. Every original size contributing to it would then be 13 or 39. To populate both phases would require one of each, since an original size fixes a single phase. Their phase ratio is 3 or 3^−1 modulo 13 up to sign, from the formula G/g with d=13g, whereas an H_13 pair has ratio ±5. These are disjoint. Thus mass below 130 is impossible regardless of the common filter or phase.

This gives the exact minimum among all physical heat marks, not merely among single-conductor formal products. Fixed-only marks cannot have this cubic field: a used conductor divisible by 13 has a full order-12 unit factor constrained at most by its sign, producing degree divisible by six. That is a concrete instance where reducing the visible lattice creates new arithmetic phase fields rather than just losing information. It does not assert critical-time synchronization across unrelated primes or any global shtuka construction.
