# Ten hot words at actual prime-gap cap eight

Littlewood proved a [cap-six gate](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md), Hardy verified the [eight hot words](https://github.com/eliottcassidy2000/math/blob/1d536d2b5d6a85829aa830228aef24871ed03ea5/research/hardy-gilbreath-cap-six-eight-hot-prime-words.md), and Weil counted their [hot islands](https://github.com/eliottcassidy2000/math/blob/5c996c029837b289e975eec67ffa45e2b7c58a8a/research/weil-gilbreath-cap-six-exact-hot-cell-islands.md). At ordinary gap cap **eight**, there are exactly two additional hot words, both at depth one. In particular there is still no hot apex on any window of at least five consecutive gaps, with starting prime above 5.

Here a hot cell has integer half-gap height at least 2 after the input row. This is a bounded-gap result and not a claim about the original leading wall.

## 1. The cap-two parity death lemma

Let a finite tape lie in {0,1,2}, and suppose its parity word is mixed. If its final parity is odd, its integer apex is 1. If it is even, there is a first all-zero parity row. The previous parity row is uniformly one (adjacent XOR vanishes) and the integer row is therefore literally all ones, since heights are bounded by 2. Its difference is the all-zero integer row. Thus a mixed parity tape under cap two always has apex equal to parity.

More generally take an integer tape in [L,L+3] and forbid neighboring extremes {L,L+3}. Its first difference row lies in [0,2]. If original parities were mixed, the first difference parity cannot be all zero. If uniformly one it is literally all ones, and the conclusion follows; otherwise the lemma applies directly. This proves exact equality with Pascal parity. In particular the positive cap-three case (heights 1,2,3) requires no prime arithmetic: subtract the minimum, or simply observe that the first row is already under cap two. The full-degree odd carry for {0,1,2,3} in [Parmenides's all-parity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/3cce6e1c9d40a2bf4a1d42cb92ec591a7d5acc30/abstract-concepts/gilbreath-cap-three-all-parity-fibers-exact-degree.md) is not contradicted: allowing both extreme values to be adjacent is essential there.

On an actual prime half-gap window above 3, if 3∤L, adjacent extremes L,L+3 are impossible: those ordinary gaps have the same nonzero residue 2L mod3, so the three consecutive prime sites would fill all residue classes. Therefore every mixed-parity actual half-gap window in [L,L+3] with 3∤L has integer apex equal to parity. This is a width statement, not an upper bound on L.

## 2. The exact cap-eight list and triangle count

For cap eight take L=1 so the half-gap alphabet is {1,2,3,4}. All mixed-parity windows have binary apices by the theorem. Uniform-parity windows have either odd half-gaps or even half-gaps.

- Odd half-gaps are ordinary gaps in {2,6}. Hardy's eight hot words survive unchanged: 6^a,2,6^b, with a+b≥1 and a AND b=0, and a,b≤3. Both bounds follow from the 3-wheel and 5-wheel, and the criterion is the scaled binary Pascal read of the unique 2. Equivalently they have length between two and four. Hardy supplied genuine consecutive-prime witnesses for each of the eight.
- Even half-gaps are ordinary gaps in {4,8}. The 3-wheel forces them to alternate: repeated 4s or repeated 8s would hit a multiple of 3. An alternating tape has a constant first difference row of 2s, hence all zeros by depth two. Its two hot words are exactly (4,8) and (8,4). Both occur: consecutive primes (397,401,409) and (89,97,101), respectively.

Thus a full triangle in any actual cap-eight block has a disjoint count: Hardy–Weil's charges within maximal {2,6} islands, plus one first-row hot cell per adjacent ordinary pair 4,8 or 8,4. A word crossing between those two alphabets cannot contribute a hot cell. Depth three is sharp already in the cap-six examples.

Neither width nor the condition on L can be increased without qualification. The consecutive primes (503,509,521) give half-gaps (3,6), hence a mixed width-three word with apex 3 when 3|L. The consecutive primes (179,181,191,193,197) give half-gaps (1,5,1,2) and apex 3 at width four with 3∤L. A direct sieve through 1,000,000 checked 25,523 eligible mixed parity words of width ≤3, with lengths 2..20 and 3∤min, against the exact parity criterion. The proof has no length limit.

Three archive cross-checks: [March run-length transfer](../05-knowledge/results/polygon_helix_knacci_s90.out) distinguishes a run identity from adjacency of its underlying symbols; [the all-field Boolean moment lift](gauss-coordinate-hypergraph-boolean-moment-lift.md) separates a finite parity read from the support invisible to it; [Mondrian minimum support](mondrian-seam-minimum-support-classification-and-first-puncture.md) emphasizes that a tight binary observer need not classify the integer geometry. In this theorem the wheel removes a specific extreme pair **before** the binary observer is applied. No independence of gaps is used; no bridge from cap eight to unrestricted gaps is proved.
