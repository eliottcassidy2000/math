# Cyclic 66/223 — 000031: mixed Pollock reflected pairs still have zero density; necessary fifth-index growth
Source: [pinned near-linear opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000031-pke-from-near-linear-goldreich/README.md), only the general notion of a resource threshold. Independent figurate number theory. Combines [Littlewood's pure tetrahedral density bound](https://github.com/eliottcassidy2000/math/commit/882931eb4ce62fed85bcce6d561e83f3e18e8e1f) and Fermat's just-reported mixed reflected pair restriction.

Let T(x)=(x³-x)/6 (positive for integer x>=2), O(x)=(2x³+x)/3 (positive for integer x>=1). Form four positive terms in two pairs sharing ANY integer or half-integer center m, each pair from either T or O, reflected indices m±a and m±b integral. Let A(X) count distinct values <=X from all choices. Then
    X/(log X)^(3/2) ≪ A(X) ≪ X/sqrt(log X).
Thus the entire mixed four-term rail, not just its pure integer-center subrail, has density zero. Moreover the number <=X expressible by this rail plus a fifth term T(j) or O(j) with j<=J is O(J X/sqrt(log X)), uniformly. In particular for J(X)=o(sqrt(log X)), density zero even with the fifth term. Equivalently fifth term magnitude o((log X)^(3/2)) cannot cover a positive fraction of targets in this restricted approach.

## Proof
Put M=2m,A=2a,B=2b and let t,o count T and O pairs (t+o=2). If N is total, exact identity
    24N = M[t(M²−4)+o(4M²+8)+3(η1 A²+η2 B²)],
where η_i=1 for T-pair and4 for O-pair. Positivity gives |A|,|B|<M all cases and N≫M³ for M larger than an absolute constant. At fixed M and types, the number of possible N is bounded by the number of DISTINCT square sums U²+V² <=8M² (U=A or2A, V=B or2B). Restrictions on parity only reduce this. By Landau–Ramanujan (as used in the preceding pure theorem), that is O(M²/sqrt(log M)). Sum M<=O(X^(1/3)); separate M<X^(1/6) as O(X^1/2) before summing. This gives upper bound for all center parities and type mixtures. Lower bound follows by containing the pure integer-centered tetrahedral subfamily, for which the cited result uses prime centers and pairwise overlap bounds.
For a fixed fifth index and type, a translate contributes at most A(X) values because the fifth term is positive. Sum over at most 2J choices; do not presume disjointness. Both polynomials are order j³, giving the stated magnitude consequence. The lower bound does not say any particular value is representable.

## Finite replay
Enumerated doubled centers and allowed nonnegative displacements for caps 10,000/100,000/1,000,000, all three pair mixtures, verifying the displayed integer identity each time. Distinct counts 3,452;31,453;288,795, with raw identity checks 8,342;88,008;901,869. Counts are finite illustrations, not the asymptotic proof.

## Archive connections
- [Fus–Ferrers twin sandwich puncture rank](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/fus-ferrers-puncture-rank-twin-sandwich-248.md): doubling center enables half-integer shifts without introducing a different quadratic radius.
- [Cubic parity FCC/BCC metagraph leaf symmetry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md): parity changes which square radii are legal but cannot increase their total count.
- [Chorded Young staircase circle/wedge](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md): area counts points; the actual arithmetic target is distinct radius, retaining a Landau logarithm.
This is a quantitative restriction on how much asymmetry the fifth term must supply in one family. It does not constrain unrestricted five-term tetrahedral or octahedral representations and does not prove/disprove Pollock.
