# Shared Catalan rounding: exact composite-modulus loose-chart formula

2026-12-13. In the same flexible-width central model and under the same
multiple-of-C constraint as the
[prime-modulus formula](https://github.com/eliottcassidy2000/math/commit/f2a563c2ff0ecc7328682b64acae115a8862c050),
the number of loose charts can also be characterized when p=2k+1 is
composite. This is not the weighted defect objective or unrestricted
Erdős #600.

Let tau=M/C mod p be the required divided total mass. Choose any
collection of vertex-disjoint signed blocks U_i=A_i union B_i, and let
d_i=|A_i|-|B_i|. Declare an edge potentially tight if both ends are
outside every block, or if they lie in opposite sides of one block.
Count every other edge once as a charged edge. Then the exact minimum
number of loose charts is the minimum charged count over those
collections for which

    gcd(p,d_1,...,d_s) divides tau.

One need never use more than omega(p) signed blocks; in particular
one block suffices for any prime power if tau is nonzero. For tau=0
use the empty collection.

## Proof

A collection satisfying the gcd condition admits r_i mod p with
sum_i d_i*r_i=tau, by Bezout. Give A_i phase +r_i and B_i phase -r_i,
and phase zero outside all blocks. The flexible rounding-box lemma
in the prime-modulus note realizes all these phases at the desired
total mass. Every potentially tight edge is tight. Some charged edges
may become tight if a phase vanishes or two blocks happen to use
opposite versions of the same orbit; the charge remains an upper bound.

Conversely start from an optimal allocation and partition its nonzero
phases into opposite pairs {r,-r}, making one signed block per used
pair. For this partition charged edges are *exactly* the loose edges.
Its imbalances satisfy the gcd condition. These two directions prove
the min formula.

For each prime factor ell of p, among those blocks retain at most one
whose d_i has the least ell-adic valuation, capped at v_ell(p).
No block is needed when every d_i is zero mod the full ell-power.
The retained blocks give the same gcd. Erasing any entire block
(turning it into part of the outside) cannot increase the charged
edge count: only previously potentially tight edges outside the
removed blocks, or inside a kept block, need remain tight, and they do.
Hence at most omega(p) blocks are enough.

## Example where one block really cannot suffice

Take p=1155=3·5·7·11 and tau=1. Use two disjoint connected
bipartite graphs with shore imbalances 771 and 505, for instance
K_(1,772) and K_(1,506). The two imbalances jointly generate all
residues mod p, so two blocks allow zero loose charts. One block
with zero charge must consist of one or both full components because
no edge can cross its boundary. Each individual imbalance is a nonunit
(771 is divisible by 3, 505 by 5). If both components are used, their
signs can only give the sum or difference, up to an overall sign.
The sum 1276 is divisible by 11; the difference 266 is divisible by 7.
Neither generates tau=1. Thus a truly shared residue budget can need
multiple independent phase orbits, not just a larger local modulus.
