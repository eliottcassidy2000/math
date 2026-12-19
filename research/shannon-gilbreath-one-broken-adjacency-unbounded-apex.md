# One broken adjacency can make every finite prime-2 apex large

This is an obstruction to a local proof that does not verify every adjacency. It is not a counterexample to Gilbreath's conjecture. The stronger distinction from [the actual hot-triangle construction](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/gilbreath_consecutive_prime_fully_separated_hot_triangles_20261214.md) is that the anchor here really is the prime pair 2,3, and all but a single transition are genuine prime adjacencies. The number of primes omitted at that one transition is unbounded.

**Theorem.** Fix integers L≥1 and H≥1 and a reduced class a mod m. Infinitely many sequences of actual primes
```
2, 3, q_0, q_1, …, q_L
```
have all q_i in the requested class, consecutive q_i, and left apices greater than H at every depth 1 through L+1. The only nonconsecutive pair is 3→q_0. The tail can use one fixed finite bounded gap shape independent of q_0.

## Real consecutive tails with strong domination

Take k large enough for L+1 in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples). Use the fixed tuple b_j=a+m A B^j where A is a large multiple of all primes ≤k, and choose B≥16(L+1)+1. The tuple is admissible: at each prime ≤k all shifts are the same, and a larger prime cannot be covered by k shifts. Also m is coprime to every shift. Some fixed ordered (L+1)-term subset of mn+b_j is consecutive infinitely often by their theorem. Its gaps g_i=q_i−q_(i−1), 1≤i≤L, are fixed across occurrences. They grow by ratios at least B−1: any difference ending at a power B^j is less than B^j times the common scale, and a subsequent difference is at least (B−1)B^j times the scale. Enlarge A at the outset to ensure g_1≥max(8,4H). Along this infinite set G=q_0−3 tends to infinity even though all g_i stay fixed.

## Parity of a single missing edge, with a quantitative error

Let D denote adjacent absolute differences, so the top gap tape is (1,G,g_1,…,g_L). At left depth r≥2 truncate after g_(r−1)=X. As a reference use the tape with G at position 1, X at the final position r, and zeros elsewhere. Assume G>X. Every cell on the right boundary is a fold of X by either 0 or G: the other parent does not see the last position and is a cell of the single G spike, hence is 0 or G and obeys Pascal modulo two. Both folds keep the boundary value in [0,G]; folding by G swaps X with G−X. The parity of the number of swaps is the coefficient at initial position 1 of the depth-r binary Pascal stencil, namely binom(r,1)=r mod 2. Consequently the reference left apex is exactly X for even r and G−X for odd r.

For two arbitrary inputs u,v, iterating the elementary inequality ||x−y|−|x'−y'||≤|x−x'|+|y−y'| gives
```
|(D^r u)_0−(D^r v)_0|≤Σ_(i=0)^r binom(r,i)|u_i−v_i|.
```
Our reference and actual tape agree at 1 and r. The error at index zero is 1, and the other gaps are at most X/(B−1)^(r−i). Thus the total error is at most 1+X[(1+1/(B−1))^r−1] < X/4 for r≤L+1 and X≥8. It follows that all even apices exceed 3X/4≥3H, while odd apices exceed G−5X/4, ultimately larger than H. Depth one is G−1. This proves the theorem.

The [growing-sieve chamber examples](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) allow almost-prime wires in general shapes. Here all labels are prime, so the only defect is relational. The [sharp affine chamber construction](https://github.com/eliottcassidy2000/abstract-structures/blob/f0f535770b0def05218aa29c3a64cf98a5296b31/research/shannon-gilbreath-sharp-quarter-scale-farey-carry-chambers.md) explains how Rule 90 can miss named sign differences; here the Pascal bit of the missing edge actually predicts exactly which apices retain its large value. The [marked two-rib uncertainty theorem](https://github.com/eliottcassidy2000/math/blob/0a6b40a1c7bbc51b9b858aa84c7f7b299a4cc095/research/weil_gilbreath_pascal_rib_pareto_by_top_support_degree_20261214.md) is a separate reason to keep coefficient support by original address. No claim is made about deleting only one prime or about nearest-neighbor structure along the actual sequence from 2.
