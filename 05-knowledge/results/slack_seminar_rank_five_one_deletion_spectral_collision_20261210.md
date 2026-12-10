# One-deletion ambiguity already occurs in dependency dimension five

The sixteen-site example in dependency dimension eight bounds the number of sites required. A different construction bounds the **dependency dimension**: five suffices, at 66 sites. [Hadamard's concurrent dimension-four construction](https://github.com/eliottcassidy2000/math/blob/cd88fa8e6b9a6acd401cd96b5d1f5dad832ebf22/05-knowledge/results/slack_seminar_rank_four_all_unmarked_deletion_decks_collision_20261210.md) closes the minimum-rank question; the example below gives a separate two-color mechanism. There is again a simple two-deletion separator.

Take the following two color classes \(S,S'\) of eight points among the 31 nonzero vectors of \(\mathbb F_2^5\), with vectors encoded as bit integers:
\[
S=\{10,15,16,18,19,21,24,28\},\qquad
S'=\{1,2,10,11,14,15,25,31\}.
\]
Their hyperplane intersection histograms are identical. For intersection sizes \(2,3,4,5,6\) the respective multiplicities are \(5,8,7,8,3\). Nevertheless they are not linearly equivalent. The only complete lines inside \(S\) are disjoint, \(\{10,18,24\}\) and \(\{15,19,28\}\); those inside \(S'\) meet, \(\{1,10,11\}\) and \(\{1,14,15\}\).

Turn the two colors into weights of generator combinations: a nonzero word labelled by \(u\) is prescribed weight \(40\) if \(u\in S\), \(32\) otherwise (and similarly for \(S'\)). For each nonzero column label \(v\), let \(c_v=|S\cap v^\perp|\), and use exactly \(6-c_v\) copies of \(v\) in a generator matrix of five rows. This is the inverse Walsh transform of the desired weights: equivalently the multiplicity is \((32-8(2c_v-8))/16\). It is nonnegative and the column count is \(66\) from the histogram. All 31 nonzero generator combinations have positive weight, so the code has dimension five. It is even with minimum weight at least four and therefore gives a distinct-site affine configuration using the standard check matrix with all-ones first row. The inequivalent colorings make the configurations inequivalent.

The common unmarked weight ledger is \(1+23z^{32}+8z^{40}\). In the shortening at a coordinate of label \(v\), the nonzero words lie in \(v^\perp\): \(c_v\) have weight 40 and \(15-c_v\) have weight 32. Thus the one-deletion deck is identical, with \(c_v=2,3,4,5\) occurring \(20,24,14,8\) times after weighting by the column multiplicities. Hyperplanes with \(c_v=6\) generate no marked coordinates.

For a two-deletion reading at distinct coordinates of labels \(v,w\), count the surviving weight-40 words in \(v^\perp\cap w^\perp\). The two exact histograms are
\[
\begin{array}{c|rrrrr}
\text{surviving count}&0&1&2&3&4\\\hline
S&456&932&618&124&15\\
S'&422&1036&510&164&13
\end{array}
\]
where repeated labels are allowed on distinct coordinates. These counts can be replayed by iterating the \(\binom{66}{2}\) coordinate pairs, or by iterating the 31 possible labels with multiplicity. This gives a separate exact instance in which the one-mark spectrum fails but the two-mark spectrum recovers the missing Fano-type incidence.
