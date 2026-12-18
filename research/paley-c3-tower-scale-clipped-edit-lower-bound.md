# Keeping the three-adic scale sharpens the Paley versus C3 tower edit bound

Let n=3^(2h+1). For every relabeling, the arc-edit distance between the Paley tournament on F_n and the iterated lexicographic C3 tower on n vertices is at least

    n/2 · sum_{j=h+1}^{2h} (3^j-3^h).

In particular the lower bound at **n=243 rises from 9,234 to 10,935**, and at **n=27 from 54 to 81**. These are lower bounds, not exact edit distances.

The [October spectral argument](https://github.com/eliottcassidy2000/math/blob/a41ab049ddca30d80460e6f6a1acdf5a57c8fdd2/05-knowledge/results/session75_overnight_black_root_spectral_20261027/session75-spectral/RESULT.md) bounds the whole trace at once. When [indexing the 9,234 occurrence](https://github.com/eliottcassidy2000/numerology/blob/a94487d7bb8786596c39cb550f45de2836ef9474/9234/collatz-square-root-period-and-paley-tower-edit-bound.md) alongside the marked Collatz CRT problem, the natural question was what happens when the ternary coordinate is retained rather than pooled. Here the improvement comes from a finite matrix calculation; no Collatz implication is needed.

## Proof

Write P for the skew ±1 Paley matrix in any labeling, with diagonal zero. The quadratic-character identity gives P P^T = nI−J, so ||P||_op=sqrt(n), independent of labeling. Decompose the skew matrix of the tower R into one matrix R_j per lowest common ancestor size 3m, with m=3^j, j=0,...,2h. The levels partition the off-diagonal support. At size 3m the block is S tensor J_m where S is the 3-cycle skew matrix. There are n/(3m) blocks. Each has two nonzero singular values m sqrt(3), so the nuclear norm of R_j is 2n/sqrt(3), independent of j. Each row has exactly 2m nonzero entries at this level.

Writing d_j for the number of disagreements on its unordered pairs,

    2nm−4 d_j = <P,R_j> <= min(2nm, sqrt(n)·2n/sqrt(3)).

The entrywise bound controls small blocks; the operator/nuclear bound controls large blocks. Rearranging gives d_j >= (n/2)·max(0,m−3^h). Summing the disjoint disagreement counts proves the statement. Equivalently this argument tests the spectrum separately at each scale and does not let the deepest sibling triple spend a correlation budget that only the coarser blocks could realize. For n=243, the m=27 and 81 layers alone force 2,187 and 8,748 edits, respectively. Improving this bound needs a coupled estimate across levels or a stronger estimate on at least one level; neither is assumed here.
