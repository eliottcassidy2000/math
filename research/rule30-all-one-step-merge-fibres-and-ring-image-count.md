# On finite rings, Rule 30 has at most three immediate predecessors

The [periodic complement merger census](https://github.com/eliottcassidy2000/math/blob/ead2ec32c91d2e34690162cf286391bb73b94d42/research/rule30-delayed-complement-mergers-periodic-rings-through-25.md) studies delayed pairs. At the penultimate step they need not still be complements. For finite rings, one can classify the entire last-step seam: **each output has at most three immediate predecessors, and the only output with three is the all-one row.** Its three predecessors are the phases of the periodic word 100, available iff 3 divides the ring length.

## Classifying a pair

Suppose F(x)=F(x+k), k≠0, with addition XOR. The local equation is
    k_(i+1) x_i + k_i x_(i+1) = k_(i−1) + (k_i OR k_(i+1)).
A 00 at (i,i+1) forces k_(i−1)=0. In a finite ring this excludes all occurrences of 00 for nonzero k. On the full line it initially permits a left zero ray, but such a ray cannot be followed by a first 1: at an edge 01 leaving the ray, the common zero-mask site's bit x_i would be pinned to 1. This by itself is consistent; the full-line exclusion of 00 therefore requires separate treatment below.

On a ring with mixed k, each zero site is bounded by 1s. The outgoing 01 edge pins its x-bit to 0. The incoming 10 edge pins that same bit to 0 iff there is another 1 before it. Thus zeros of k must be separated by runs of at least two ones. Within each one-run, the first two x bits differ, and every remaining bit equals the second. There is one free bit per one-run; these choices all work. For k≡1 the equation says x_i=x_(i+1), giving just the two constant ordered inputs.

On the full line, if a mixed nonzero k contains 00 then consistency of the 00 equation propagates zeros to the left, hence k has a left zero ray followed by its first 1. If k has no 00 then the same isolated-zero conclusion as above holds everywhere (including cases with only finitely many zeros). We now bound the possible triples without incorrectly discarding left zero rays.

## Why triples are rigid, including on the full line

If two distinct rows merge, their discrepancy cannot have a rightmost 1: a rightmost 1 forces an output difference one position to its right by left permutivity. Hence for any finite family of distinct predecessors there is a common sufficiently far-right cutoff past which each pair discrepancy has no 00. Indeed any occurrence of 00 forces the entire half-line to its left to be zero, whereas some 1 has already been seen for each pair beyond the chosen cutoff.

Past this cutoff, for three predecessor rows no column can have all three entries equal. At an all-equal column all three pair masks have a zero there, so they would all have to differ pairwise at the next column, impossible for binary values. In each other column exactly one pair agrees and its common bit must be 0 by the outgoing 01 pin. Thus each column is a singleton 1 among the three rows. The same singleton cannot recur one or two positions later, because its complementary pair mask would have zeros that close. The row tails are therefore phases of 100, and the common output has a right tail all one.

To propagate this conclusion left, note that for given output row and prescribed two right neighbor bits, the next bit to the left is determined. More explicitly, if the three currently known pairs of columns form two distinct singleton positions, their coordinatewise OR has two ones and one zero. At the next column to the left, asking for output 1 gives the third singleton; asking for output 0 gives a column with two ones instead. In the latter case its agreeing pair has common bit 1 and, toward the right, that pair differs in the following column. At this point the 01 equation would instead allow common bit 1 precisely if the pair also agreed one site farther left. This leaves a possible left zero ray for that pair. Consequently the full-line classification of triples cannot conclude without examining this nonperiodic boundary. **The exact bound and the triple classification in this note are on finite rings, where the left-ray exception is impossible.** On the full line the argument proves the right-tail classification, not the all-one-output assertion.

On a ring there is no cutoff needed. Every column has a unique singleton, and it takes the three row labels cyclically. The output is all one. A fourth predecessor is impossible: pick any column; the sums of the bits in its four different triples would all be 1 over the integers, forcing its four bits to be equal, incompatible with triple sum 1.

## Exact ring image counts

Let A be the transfer matrix on states 0,1,2 recording the number of consecutive ones since the last zero of k, capped at two. The edges 0→1, 1→2 and 2→2 have weight 1, and 2→0 has weight 2 (one binary free bit per new one-run). Then det(I-zA)=1−z−2z³. The all-one mask contributes 1 to tr(A^n), but has two ordered inputs, not one; the rest of the trace enumerates the ordered pairs. Therefore the number of unordered colliding pairs is
    M_n = (tr(A^n)+1)/2.
Put T_n=1 if 3 divides n and 0 otherwise. The numbers of ring outputs with respectively 0,1,2,3 predecessors are
    M_n−T_n,   2^n−2M_n+3T_n,   M_n−3T_n,   T_n.
In particular M_n grows as λ^n/2, where λ^3−λ²−2=0 and λ>1. Direct enumeration checked all four counts through n=16.

The polynomial is exactly the denominator for the [five-position balanced affine control's guarded run language](https://github.com/eliottcassidy2000/math/blob/56e4fd82ca3e85254f5bb9bd42e562ef83912935/research/affine-fixed-center-guarded-run-monoid-and-sharp-census.md): in both settings one binary label per return at minimal spacing three creates the same renewal count, though the labelled words themselves are different. Related archive paths: [marked cross-fold sign](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [guarded Zeckendorf address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [persistent finite-period marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). These are exact finite-ring image counts, not fixed-seed prize claims.
