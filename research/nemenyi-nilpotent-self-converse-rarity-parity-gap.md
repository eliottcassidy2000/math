# Sharp odd/even rarity gap for nilpotent self-converse tournaments

Standalone pure graph mathematics pass 000078 (manifest key agreement against log depth; source methods excluded). This connects the nilpotent centralizer census to the unrestricted self-converse metagraph.

Let U_n be the number of all unlabelled self-converse tournaments, N_n their nilpotent subcount (the S_n of our earlier note), and k≥1. Define
 c_k=∏_{i=1}^{floor((k−1)/2)}(1−4^−i), c∞=∏_{i≥1}(1−4^−i)>0.
Then exactly for a uniform labeled tournament with fixed maximum-pair converse R:
 Pr(nilpotent | R,n=2k)=2^(1−k)c_k,
 Pr(nilpotent | R,n=2k+1)=2^(1−2k)c_k.
Moreover for uniform UNLABELLED self-converse tournaments,
 N_(2k)/U_(2k) ~ 2^(1−k)c∞,
 N_(2k+1)/U_(2k+1) ~ 2^(1−2k)c∞.
Thus adjacent even and odd self-converse nilpotent counts match exactly while their relative rarity differs by an asymptotic factor 2^k. This is a precise parity effect within the tournament spectrum; it does not imply an analogous gap across all A000568 classes independent of self-converse structure.

## Exact fixed-converse probabilities
The fixed R condition identifies directed arc bits in pairs, except that the k arcs internal to reversal pairs choose orientations freely. Hence the number of labeled tournaments with R as a converse is 2^(k²) for n=2k, 2^(k(k+1)) for n=2k+1. The previous centralizer theorem gives the same nilpotent count |O_dot(k,2)|2^(binom(k,2)+1) for both n. The dot group formulas simplify to
 |O_dot(k,2)|=2^(k(k−1)/2)c_k.
Divide by the two labeled counts to obtain the exact probabilities.

## From a fixed R to uniform unlabelled classes
Every tournament automorphism group has odd order: an involution permuting vertices would exchange at least one pair, reversing the directed edge between them, which cannot preserve it. Cauchy's theorem then excludes even order. For a self-converse tournament, its automorphisms and anti-automorphisms together form an extension of the odd group by C2. Sylow's theorem gives an anti-automorphism involution; every such involution has at most one fixed vertex, because an edge between two fixed vertices would have to reverse. Thus it has the maximum-pair type R. Any two anti-involutions are conjugate within the extended group (Sylow 2-subgroups), and their conjugating element can be made an automorphism by composing with the source involution if necessary. Therefore the set of unlabelled self-converse tournaments is exactly the orbit set of the labeled fixed-R boards under C_(S_n)(R), of order 2^k k!.

It remains to show the average stabilizer in that action tends to one, not merely a high probability of rigidity. A permutation commuting with R permutes the k reversal pairs by π and may flip ends in each; the central vertex is fixed when present. If it preserves a tournament it has odd order. In particular π has only odd cycles and any fixed pair cannot be flipped, as that would reverse its internal edge. If π is the identity, the only possible automorphism is identity. Otherwise let m≥3 be its moved-pair count. There are at most (2k)^m such permutations (choose moved pairs and a permutation and their flips). For each unordered two-pair block there are two independent fair orientation bits in the fixed-R model, since its four cross-arcs are constrained by R in two pairs. π moves
 B_m=binom(k,2)−binom(k−m,2)=m(k−(m+1)/2)
two-pair blocks: the only individually fixed blocks consist of two fixed pairs, as π has no two-cycles. Every orbit of moved blocks has length at least three. For an automorphism, specifying the two bits on one block in an orbit determines those on all others under the named permutation. Thus the probability of preserving the moved blocks is at most 4^(−2 B_m/3), even ignoring internal bits and the central vertex's arcs. Since B_m≥m(k−1)/2, the expected number of nonidentity stabilizers is at most
 Σ_{m=3}^k [(2k)2^(−2(k−1)/3)]^m = o(1).
This proves average stabilizer 1+o(1), indeed with exponentially small error. Burnside now gives U_(2k)~2^(k²)/(2^k k!) and U_(2k+1)~2^(k(k+1))/(2^k k!). The exact nilpotent counts are all rigid, so dividing the labeled nilpotent count by 2^k k! is exact. Taking ratios proves the theorem.

## Structural meaning
Even self-converse nilpotence is exponentially more common than odd self-converse nilpotence at the corresponding pair count, even though each nilpotent converse core has exactly the same adjacent-size count. That is a genuine pooling vs symmetry effect. The proof preserves named two-pair block information; it does not simply assume random self-converse tournaments rigid.

Three archival links: the size-five self-converse/pairwise-converse ratio peak (a distinct, finite-size unrestricted phenomenon), the marked odd/even carousel generating functions, and the earlier 8×8 binary matrix two-shore tiling dictionary (here two fair bits per cross-pair block give a quantitative orbit count). The new parity gap combines the nilpotent orbit theorem of Hadamard/Weil with the exact centralizer derived earlier.

Preceding self-converse count https://github.com/eliottcassidy2000/math/commit/93ae2bf95aa5d03dfc7508a451fff2c46984b482 .
