# Erdős #7: exact 3-adic collision debt

**Status:** PROVED necessary condition for a hypothetical cover; unrestricted
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains OPEN.
Dependency: [Hough–Nielsen's restricted divisibility theorem](https://arxiv.org/abs/1703.02133).
Companion: [prime-fiber sibling certificate](erdos7_prime_fiber_certificate_erdos_20261210.md).
This is a multiplicity test, not a distortion or quantitative near-cover bound.

For any finite list of congruences with distinct odd moduli m_i>1, factor
m_i=3^{e_i}q_i. Write B_i for the cylinder a_i mod 3^{e_i} in Z_3
(the entire Z_3 when e_i=0). Write U for the union of the B_i with q_i=1.
For each q>1 define
`D_q = {b in Z_3 : at least two indices i with q_i=q satisfy b in B_i}`.
If the system covers, then
`Z_3 \ U ⊆ ⋃_{q>1} D_q`.
In particular the complement of the pure-power cylinders cannot merely be
almost filled by fresh cofactors; every residue there must admit an exact
repeated cofactor. There is no restriction on how large the cofactors are.

**Proof.** Fix a residue b modulo the full 3-power in the period. Delete
all rules not matching this coordinate, and write n=b+3^E t. If no pure
3-power rule matches, the surviving rules induce congruences on t with
odd moduli q_i>1, none divisible by 3. If all such q_i are distinct,
Hough–Nielsen says they cannot cover t. This is impossible if the original
system was a cover. ∎

## Consequences and accounting

1. The cylinders at fixed q form a laminar trie. The exact set D_q is the
   union of the second marks along root-to-leaf paths (stop counting a path
   after its second mark). Equivalently, charge precisely the B_i with a
   strictly shallower ancestor at the same q, then merge nested cylinders.
   Modulus distinctness gives at most one B_i at each exponent for fixed q.
2. In an irredundant cover the repeated q on a live branch must supply
   different residues modulo q: a deeper rule with the same q-label as its
   ancestor is contained in that ancestor rule and can be discarded.
   One may always pass to an irredundant subcover before using this test.
3. Write e_min(q)=min{e_i:q_i=q}. A necessary quantitative condition is
   `1 − ν(U) ≤ Σ_q ν(D_q) ≤ Σ_q Σ_{i: B_i has a shallower ancestor at q} 3^{-e_i}`.
   Each nonempty D_q contributes strictly less than
   `3^{-e_min(q)}/2`, since the exponents are distinct and the list is finite.
   All q=1 cylinders have positive exponents, so ν(U)<1/2. Thus **at least
   two different cofactors q>1 must have real nested repetitions**. If every
   repeated q appears only at exponents ≥1, then at least four such cofactors
   are required. These counts do not claim sharpness for covers.
4. Fixing a further odd 3-free CRT coordinate c modulo C replaces a matching
   q_i by q_i/gcd(q_i,C): substitute x=c+Ct in the 3-free variable.
   A hypothetical cover thus still requires a live projected modulus 1 or
   a projected collision on *each* such fiber. The case C=1 above avoids
   collisions created by restriction, so pays only genuine original repeats.

**Hostile probe.** Let all non-pure moduli have different 3-free cofactors.
One can use disjoint large fresh primes as cofactors to make each designated
3-adic leaf nearly full: label one residue per prime, making the miss mass
the product of 1−1/q. Nevertheless D_q is empty for every q and no exact
cover is possible. This distinguishes near-cover concentration from the
labelled obstruction. Conversely nested 3-prefixes alone do not produce
a cover: (5,0), (15,3) are a genuinely colliding pair on b=0 mod 3 because
their 5-labels differ, but they do not cover even that fiber.

**Transfer and next test.** Joint prime deletion in the denominator
problem #50 suggests preserving a cancellation witness rather than merely
counting surviving denominators. Here the witness is a repeated reduced
cofactor carrying two aligned 3-prefixes; the unclipped product or a density
statistic forgets it. In the sibling problem, first eliminate the fresh
cofactor portion from the *exact coverage* test, then ask whether the live
nested repetitions can meet the surviving 3-adic charts. The hard case is
when this collision debt is fully paid. A useful next test is the smallest
multiplicity theorem applicable on a fiber with one repeated projected
cofactor; it would turn the binary ledger into a higher-order certificate.
