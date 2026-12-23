# Self-converse symmetry-deficit clock and the 2-to-6 anti-cycle threshold

Cycle 52/223, 000037 (manifest-only scope). Companion to the [ordinary tournament layer law](https://github.com/eliottcassidy2000/math/commit/a73764fe958088816d29431ef46bae4b599c040a).

Write n=2m+ε, ε∈{0,1}. A permutation can be an anti-automorphism of a tournament iff it has ε singletons and all other cycles lengths 2a_i with a_i odd. Indeed an odd cycle length>1 makes its odd power reverse an arc whose endpoints it fixes; two singletons also impossible. A half-turn inside a 2a cycle reverses its antipodal pair and therefore requires odd a. All other edge orbits are then consistent. Number of independent orientation bits is O=m+2Σ_(i<j)gcd(a_i,a_j)+εc, where c is the number of even cycles. The maximum O0=m²+εm occurs for matching involutions (all a_i=1).

## Exact layer law
Put a_i=2b_i+1 on nontrivial a_i>1, b_i≥1, r=Σ b_i, t=#such indices, c=m−2r, G=Σ_(i<j)(gcd(2b_i+1,2b_j+1)−1) over nontrivial indices only. Then
O0−O=2rn−4r²−2r−2G.
The number of permutations of this type relative to the matching involutions is
4^r (m)_(2r+t) / Π_j (2j+1)^(multiplicity j)(multiplicity j)!.
Twisted Burnside counts self-converse UNLABELED tournaments S_n directly: summing anti fixed boards over permutations divided by n!, since each self-converse orbit contributes n! pairs (board, anti-map). Thus
S_n=(2^(m²+εm)/(2^m m!)) Σ_(r≥0) 2^(−2rn+4r²+2r) L'_r(m),
where L'_r=4^r Σ_partitions b of r (m)_(2r+t) 2^(2G)/denominator as above.
As before G≤r(r−1), equality only for all b_i=1. First nonmatching correction is a 6-cycle replacing three transpositions, namely 4(m)_3/3 ·2^(−2n+6). The next layer consists of two 6-cycles and a 10-cycle; deficits 4n−24 and 4n−20 respectively. This is the exact 2→6 threshold for anti cycles, distinct from an automorphism-tower equivalence.

For fixed R≥1, the tail r≥R is O_R(m^(3R)2^(−2Rn+6R²)): the lower deficit 2rn−6r² has successive increments ≥n−6 for r≤n/12; multiplicity grows at most (8m³)^r; beyond n/12 up to n/4 the deficit is ≥n²/8−O(n), enough to dominate all n! permutations. Consequently S_n/T_n ~ (n!/m!)·2^(−m²−εm), sharply exhibiting the even and odd rails. This strengthens the preexisting order-five ratio comparison by exposing all oscillating symmetry layers rather than merely bounding them.

## Named triangle modules under a fixed reversing involution
In a tournament with Aut exactly C3 supported on one directed triangle module, any anti-map must preserve the unique moved three-set: the anti-map normalizes Aut. A reversing involution on that triple fixes one vertex. Every self-converse tournament has an involutory anti-map: square of any anti-map lies in the odd-order Aut group, so take its odd-order part out by an odd power. At even n such a fixed vertex is impossible. Hence the dominant rare ordinary symmetry type C3 on one triple cannot occur on the EVEN self-converse rail.

Condition instead on a particular reversing involution τ and choose its fixed tournament uniformly. For n=2m+1, any triple preserved by τ consists of its singleton and a matched pair. It is a directed triangle with probability 1/2 (two internal bits, two of four possibilities). Each of the remaining m−1 τ-pairs supplies three independent external bits; exactly one free bit survives requiring that triple to be a module. Thus each of the m candidate invariant triangle modules occurs with probability (1/2)4^(−m+1), and the expected count is m·2^(−n+2).

For n=2m, a directed triangle module and its distinct τ-image can be required DISJOINT. Choose three τ-pairs and select one endpoint of each, unordered with its complement: 4 binom(m,3) possibilities. Inside the first triangle the cyclic probability is 1/4, the second is determined; between two triples the 3×3 cross board is symmetric (six bits), and constant precisely with probability 1/32. Each of the m−3 other τ-pairs has six independent bits to the two triples; module constraints leave two, costing 1/16. Thus a named disjoint exchanged triangle-module pair occurs with probability 2^(−2n+5), and its expected count is 4 binom(m,3)2^(−2n+5). These are exact first moments under a named involution, not a proof excluding other symmetry types or an asymptotic for its full stabilizer.

## Archive joins
- [March involutory anti-automorphism census](https://github.com/eliottcassidy2000/math/commit/973512db4d330f6e1ba2061da4909084adba2e5a): n=6 first observed noninvolutory anti-maps and fixed-point parity.
- [Twisted binary matrix rails and size-five maximum](https://github.com/eliottcassidy2000/math/commit/e1f304a239162bd81621d8ea7c688d8c719b2e43): the actual named involution folding.
- [Global self-converse cutoff](https://github.com/eliottcassidy2000/math/commit/e6fcffbe61f15defc89357acdc36fc0f339f98f7): finite ratio exclusion, compared here with the exact asymptotic correction.
No Chan–Pak or automorphism-tower equivalence claimed.