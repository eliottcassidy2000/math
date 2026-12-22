# Erdős #25: local summability need only cover the periodic survivor support

2026-12-22. A countable finite-cylinder criterion for the original distinct-modulus delayed row model. It complements [Shannon's weighted covariance theorem](https://github.com/eliottcassidy2000/math/blob/e8583100fe308a5364a50898c9093246b0a7a1c2/research/shannon-erdos25-positive-covariance-graph-capacity.md) and [Erdős's conditioned-core bounded-read theorem](https://github.com/eliottcassidy2000/math/blob/e25692a2e848b70d9b5d721fc5bf6316390998d4/research/erdos25-conditioned-core-bounded-read-capped-block-density.md). No uniform core, finite conflict coloring, or bounded prime fanout is required for this sufficient condition. Unrestricted #25 remains open.

## Criterion and exact bound on the unresolved density deficit

A row of modulus n_i forbids one residue a_i mod n_i, only at positive integers x>=n_i. Assume physical moduli are distinct. In the profinite completion of Z with normalized Haar measure mu, let A_i be the undelayed cylinder, E_N the complement of the first N cylinders, and E=intersection E_N, delta=mu(E). The delayed integer survivor set is S. The usual finite-prefix comparison gives upper natural density of S at most delta.

A finite-modulus cylinder B is good if

    sum_{i:A_i intersects B} 1/n_i < infinity.

Equivalently sum_i mu(A_i | B)<infinity: for B modulo M each nonzero conditional mass is gcd(M,n_i)/n_i, between 1/n_i and M/n_i. Let G be the union of all good cylinders. Then

    mu(E∩G) <= lower natural density of S <= upper natural density of S <= delta.

In particular if mu(E\G)=0, the delayed set has natural density exactly delta. Fixed-window count distributions and all moments then have natural-start limits equal to the full periodic Haar model.

Proof. On a good cylinder B compare S with the first N delayed rows. A row activated at n_i and with x<=X has at most floor(X/n_i) hits, independent of its residue, and a disjoint row never hits inside B. Therefore the total difference on B is at most X sum_{i>N:A_i intersects B} 1/n_i, tending uniformly to zero. Finite rows have the same limiting density as their periodic cylinders. Thus the density of S on B is exactly mu(E∩B). Any finite union of good cylinders can be disjointly refined by their common finite modulus. Refinements remain good, so the density on that union is mu(E intersect union). Increasing a finite family to cover G and using continuity from below gives the lower bound; the upper bound is the finite-prefix bound. If the bounds agree, S has density delta. In that case the difference density between S and its Nth delayed approximation is exactly mu(E_N)-delta; a finite window of length H sees a discrepancy with upper frequency at most H times that difference. Its finite count distribution and moments therefore pass to the periodic model.

The useful point is that G need NOT cover the ambient Haar space: only the periodic survivor measure needs to be resolved. No separate density proof is needed on a residual region that contributes zero to mu(E). More generally for finite blocks one may use a conditional capped-charge bound on each good cylinder instead of the sum of individual row reciprocals. The proof is unchanged as long as the bounded-cylinder tail tends uniformly to zero.

## Strict example with no single finite core, and nonsparse infinite shared primes

Choose disjoint sets P={p_1,p_2,...} and Q of odd primes, both with divergent reciprocal sums (partition the odd primes greedily into successive blocks each carrying reciprocal sum at least one and alternate). Use Q only as private leaves.

At each core prime p_i mark its accepted residues 0,...,(p_i-3)/2 (the lower half, of size (p_i-1)/2). Partition the profinite space by the first index j at which a core residue fails this test. Refine each first-failure event into literal residue classes B_{j,a} modulo M_j=p_1...p_j. They are mutually disjoint and cover Haar-almost all points because each acceptance probability is below 1/2.

Fix J large. In each atom with j>=J, choose a finite set of globally fresh private primes q from Q with sum 1/q>=M_j. For each chosen q use the row of distinct modulus n=M_j q having residue x=a mod M_j and x=0 mod q. Earlier atoms j<J have no rows. All rows from other atoms are incompatible with B_{j,a}; within this atom there are finitely many rows, so it is good. Conditional surviving density is the positive product of (1-1/q) over its chosen primes. Thus the theorem proves natural density at least 1-2^(-(J-1)), arbitrarily close to one. Yet the raw reciprocal sum is at least one per activated atom, hence divergent. Every core prime p_i occurs in infinitely many physical row moduli.

There is no fixed finite modulus M such that each of its atoms is either summable or has zero periodic survivor mass. To see this choose a residue class modulo M which accepts all core primes dividing M, and is nonzero at all private primes dividing M. Infinitely many late first-failure atoms are compatible with that class: for stages after every core prime dividing M, choose any allowed prefixes followed by a failing residue at the new prime. For each such good atom the raw reciprocal mass of its rows incompatible with the class can only come from the finitely many private primes dividing M; those globally fresh primes are used in finitely many rows. Thus inside the chosen M-class total conditional row mass diverges. Nevertheless that class has positive survivor mass: choose one compatible first-failure atom, then avoid its finitely many private rows by CRT (the private primes already fixed by M are nonzero). Hence the conditional Gram-zero mechanism cannot dispose of that class, nor can conditional raw summability.

Also no finite core plus spare sparse common prime set can make all remaining prime fanouts bounded: the set P has divergent reciprocal sum, so at least one core prime lies outside any such deletion of common primes; that prime still divides infinitely many rows in every finite-block decomposition. This separates the example from the stated bounded-remaining-prime-read hypothesis, not from every possible reorganization of the sieve. Unlike a countably infinite core made solely of a single p-adic valuation, the stopping register uses genuinely nonsummable distinct primes. All constructions use physical activations at the full row modulus; no unactivated truncation is substituted.

## Three fresh archive connections

* [Rule126 panel disintegration dimensions](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/littlewood-rule126-panel-disintegration-dimensions.md) separates marginal mass from the conditional cylinder law; here only the survivor-weighted unresolved part decides whether local summability suffices.
* [THM-2253 online dyadic contrast tournament extractor](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/01-canon/theorems/THM-2253-online-dyadic-contrast-tournament-extractor.md) treats the actual first stopping address as a disjoint terminal-cylinder family; our first-core failure gives a countable rather than uniform finite conditioning register.
* [Principia stationary inverse-set power saving](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/gauss-principia-collatz-stationary-inverse-set-power-saving.md) keeps the disjoint valuation cylinders and the finite counting remainder distinct from one-orbit behavior. Here finite-prefix density and the lower limit on infinite delayed tails are similarly distinct.

The present result does not prove the good-cylinder property for arbitrary rows with positive survivor measure. In the genuinely unresolved case the periodic survivor support can be carried by points whose every finite compatible cylinder has divergent row mass; a more flexible local charge or new cancellation estimate is required there.
