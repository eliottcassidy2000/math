# Zero-target CRT half-banks: the signed-magnitude embedding and a 3×3 trade

This extends the [two-factor signed Ferrers classification](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md). The concrete connection to the [archive's reflected safe packets](https://github.com/eliottcassidy2000/abstract-structures/blob/c5234d70874dea210a60019fff3c7bcccfafa5bc/abstract-concepts/reflected-safe-packets-and-integral-eigenspace-gluing.md) is that half density again saturates all antipodal pairs, but membership in distinct pairs does not force the absence of a four-way trade.

## Exact dictionary, with arbitrary numbers of selected magnitudes

At each of d odd prime factors p>3, select nonzero magnitudes (unordered pairs {a,−a}) and take their signed Cartesian product. Replace ±a in each factor by ±e_a in a separate free integer coordinate block; write V(x) for the resulting signed-magnitude vector. Four labels give both index sum and cube sum zero in every factor iff their four V-vectors sum to zero over the integers. Indeed, eliminating the fourth index from the two moment equations yields −3(x₁+x₂)(x₁+x₃)(x₂+x₃)=0 in the field. This is exactly the assertion that each local multiset is two opposite pairs. Conversely, a balanced magnitude vector gives these literal pairs. For a bank pulled back to prime powers the criterion is unchanged: reduction is necessary, while exact opposite representatives can be chosen for each local pair and combined by CRT. Repeated residues are allowed; take distinct period copies for physical indices.

A four-avoiding half-bank selects one member of each global antipodal pair (otherwise use the pair twice). Let U be all V-vectors with positive sign in the first factor, and let A⊂U consist of the positive representatives that are selected. The bank consists of A and −(U\A). Every zero four-tuple has two terms from each side, by summing all coordinates of the first block. Thus exact avoidance is
`(A+A) ∩ ((U\A)+(U\A)) = ∅`
with all vector sums over the integers. In particular, a linear threshold suffices, but the converse need not hold.

## Why two Ferrers numbers recur in the cube

A factor with one magnitude is a sign bit. For two magnitudes use the invertible linear transform e₁↦(1,1), e₂↦(1,−1); the four local choices become the entire sign square. It preserves and reflects zero sums, also with multiplicity. Thus selecting one or two magnitudes per factor, with D the sum of these local dimensions, is exactly the single sign-cube problem in dimension D. In particular the original Ferrers counts at (1,2) and (2,2) must equal the three- and four-dimensional sign-cube counts 14 and 104. This is a bijection, not just a numerical match; independent bits obtained from one prime do not become new CRT factors.

For a single D-dimensional sign cube, translate the D−1 remaining signs in U to {0,1}. A+A meets the opposite color pair sums exactly when a subcube contains a monochromatic diagonal of each color: the binary pair sum is determined by its XOR mask (free coordinates) and AND mask (fixed ones). Two distinct pairs in the same bucket are disjoint. The usual Boolean term is [2-asummability](https://epub.uni-bayreuth.de/id/eprint/2766/1/Characterization_Threshold_Functions.pdf). Counting all colorings gives:

| D | Rival pairs of subcube diagonals | Safe half-banks |
|---:|---:|---:|
| 2 | 0 | 4 |
| 3 | 1 | 14 |
| 4 | 12 | 104 |
| 5 | 100 | 1882 |

Replay: for m=D−1, loop all 0≤x≤y<2^m, bucket by (x XOR y,x AND y), then loop f=0,…,2^(2^m)−1. A coloring survives exactly if no bucket has both an all-1 pair and an all-0 pair, where color of v is bit v of f. This checks all 65,536 colorings at D=5, not just visible lower-dimensional faces. For instance in m=3, color exactly 000 and 111 red. Every square face has at most one red point, yet the red long diagonal has the same sum as the blue pair 001,110.

## A half-bank that avoids four but first fails at six

Here is a direct assignment-matrix certificate, with no assumption on the small-D enumeration. In m=9, write a Boolean vector as a 3×3 matrix X. Use the linear weight W(X) whose six base-4 digits are the three row sums and the three column sums. The digits are 0 through 3, so the level T with six digits all 1 is exactly the six permutation matrices. Put W>T on the positive side A, W<T on the other, and on W=T put the even permutations in A and the odd ones outside.

Any candidate 2-versus-2 equality must be on W=T, by the inequality on each side. The sum of two permutation matrices uniquely determines the unordered pair: after removing doubled edges, the union in the bipartite assignment graph is either empty or a single alternating cycle (two distinct nontrivial cycles would require at least four rows); it has only one unordered split. Therefore the coloring is 2-asummable. But the sum of the three even permutation matrices and the sum of the three odd ones are both the all-ones matrix. On a ten-factor sign cube this gives six distinct sign labels with balanced coordinates, hence zero index sum and cube sum. If all primes exceed 6, the index-sum equation by itself forces balance on a single sign cube for every tuple of length at most six, because each local sum is a nonzero magnitude times an integer of size at most six. The bank has no zero tuples of lengths 1 through 5 (odd lengths cannot balance, and opposite pairs are absent), and its first return is at six. No strict linear half-space on the sign cube can produce it, because the six selected vectors sum to zero.

This obstruction also appears at full unit-core half density for any ten such primes. Pick one marked magnitude per prime, and outside that marked cube select the vector whose sign is positive at the first unmarked magnitude in a fixed order. This is sign-of-linear-score off the marked cube, using dominating powers of 3 on the ordered unmarked signed coordinates and zero coefficients on marked ones. Every selected off-cube member has strictly positive score, so no balanced tuple can contain one. The exact four-slot criterion proves avoidance on the full unit core, and the six-slot return in the marked cube survives. We do not assert that a six-slot zero on the full unit core must be balanced. This is an extremal modular construction for two moments, not a positive-index Pollock representation bound.
