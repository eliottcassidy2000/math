# Conditional readers: disclose a phase difference only when it matters

This combines the [aliquot-20 / order-five quarter-turn](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) with the [marked elliptic pair reader](../grh_prime_pair_geometry_torsion_20261209/README.md). The common operation is to compute only the tag still needed in the current fibre.

## 1. Start with a tournament node; read only the remaining bit

The starting node is the unlabeled order-five tournament modulo converse. Let A be its set of possible clock phases. The fibre sizes, in the replay's canonical node order, are 1,2,10,1,9,9,11,5,13,3. The edge observation at shift t is the quotient orbit Q(x+t) in the exponent clock, or Q(F^t(W)) in the aliquot clock. Here F(W)=9W−21 and the starting origin is 4.

**Low-query version.** Do nothing in the two singleton fibres. On every other fibre choose a delay from the following table. A dash means no read.

| Canonical node | Size | Exponent offset | Aliquot offset |
|---:|---:|---:|---:|
| 0 | 1 | – | – |
| 2 | 2 | 1 | 1 |
| 4 | 10 | 12 | 1 |
| 5 | 1 | – | – |
| 8 | 9 | 9 | 13 |
| 10 | 9 | 5 | 11 |
| 12 | 11 | 2 | 21 |
| 40 | 5 | 2 | 1 |
| 41 | 13 | 2 | 12 |
| 76 | 3 | 0 | 0 |

Only node 41 can require a second probe. In the exponent chart its first query leaves a unique unresolved pair {14,45} (both give edge report 2); a yes/no test for report 14 at offset 0 separates them. In the aliquot clock the pair is {38,40} (again report 2); at offset 1 their reports differ, so only a yes/no test is needed. Thus starting from the node, 2 phases need no query, 60 need one, and 2 need one plus a single bit; mean number of queries is exactly 1 under uniform phases. The exhaustive delay check proves this optimal among policies starting with the observed node and asking about one freely selected delayed edge per query. In the 13-state fibre no individual edge read is injective, so at least two phases need a second query.

**Low-bit version.** Instead of reporting a whole edge, return whether its label lies in a selected set. At each step the replay groups the *current* candidates by the delayed label. A small subset-sum over the bucket sizes chooses a union of exactly floor(|A|/2) candidates. If necessary it tries a new delay. This gives a balanced decision tree in every one of the ten fibres, in both charts. On each branch the only sent information is the bit membership in the chosen union, not the edge name. The code checks literal decoding on every phase, not just leaf counts.

A fibre of m states needs worst-case ceil(log2 m) bits. Its minimum possible sum of binary depths for uniform inputs is \(m(b+1)-2^b\), where \(b=\lceil\log_2 m\rceil\): if two leaf depths differ by at least two in a full tree, move a deep sibling pair to a shallow leaf and put a leaf where the pair was; the sum strictly decreases. In a balanced tree equality is attained with leaves at b−1 and b. The constructed trees attain both optima simultaneously. They send no bits for the two singleton phases, at most four on any phase, and exactly **199/64** follow-up bits on average after the node report, with no distributional assumption except for taking that stated mean.

## 2. Uniform rule at every order

For any specific coarse report, retain only its currently possible fibre A. The two quarter-shifted edge observations are injective jointly by the earlier all-order theorem. Partition A first by one edge view, disclose only its conditional bucket, and ask the other edge view only within buckets that remain nonsingleton. Swap the two views whenever that is cheaper for the fibre. For an already known edge report the fibre has size two or four, and the second (quarter-turn) view is injective on it; report just 1 or 2 bits respectively. This is exact and optimal at every n>=5. For a general starting coarse observer one can implement the two-stage scheme using prefix codes per bucket, with mean below H(phase | coarse report)+2 bits by the usual ceiling lengths and the chain rule. The order-five balanced construction removes even this ceiling loss down to the optimal binary tree bound, while constraining each individual test to a single delayed edge.

## 3. Same fusion for the prime-pair edge: relative return, not absolute labels

In the level-108 cubic benchmark, write A_p for the real two-dimensional standard matrix from the same three marked elliptic torsion lines, modulo the constant direction. Its trace is the prime coefficient a_p. A transposition has trace zero, so **discard a candidate prime pair as soon as either p or q is 2 mod 3**; do not read the ternary label there.

Otherwise both matrices lie in the rotations C3. There are just two relative routes: product with the other rotation, and product with its inverse. At the matrix level the two pictures combine by Cayley–Hamilton:
\[
\operatorname{tr}A\,\operatorname{tr}B
=\operatorname{tr}(AB)+\det(B)\operatorname{tr}(AB^{-1}).
\]
Indeed \(B+\det(B)B^{-1}=(\operatorname{tr}B)I\), and multiply by A before tracing. On the rotation rail each return has trace 2 if it closes and -1 otherwise. If r(p,q) in {0,1,2} is the number of the two routes that close, the exact signed prime-pair weight **before** the geometric and logarithmic factors is
\[
a_pa_q=3r(p,q)-2.
\]
A change in the choice of marked cubic generator at either prime exchanges the two route labels without changing the count. In particular one needs neither individual chirality for the edge, nor a permanently chosen labeling of the three lines. Work with their relative displacement in the common rotation group. This is the smallest possible pair statistic here (the three products -2,1,4 are distinct). The finite exact flag is one for two nontrivial rotations, zero for exactly one identity, and two for two identities. The trace identity holds even when reflections enter, with the displayed determinant correction.

Consequently the prime-graph inequality can be posed entirely as a weighted count of relative returns on the p=q=1 mod 3 rail, with a known baseline of two units per allowed edge; the inert comparisons cost no cubic read at all. This is an exact way to combine the elliptic marking with the graph reader while forgetting individual signs that the pair does not use. It does not estimate the resulting weighted return count or settle GRH.

Run node replay.js to emit both sets of balanced trees and verify every decoding path, the optional single-bit repair, and the cubic pair equality.
