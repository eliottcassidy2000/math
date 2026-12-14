# The 59-label chart implements every code with three taps, and optimal codes with two

In the 18 homogeneous 59-label shapes, a query at one named Rule 90 cell is an 18-bit truth table. Consider protected frames that return one XOR of specified cells; flips and marked erasures occur **after** the XORs. This extends the earlier [Paley-11 code through distance six](https://github.com/eliottcassidy2000/math/blob/5a029a31f83df2c5bf650a983790b38ddcbffaf5/research/nemenyi_gilbreath_homogeneous_59_paley_pooled_error_erasure_20261214.md).

**Universality.** The chart has 1,487 distinct literal-cell truth tables (including zero). Exactly 209,246 further tables need two taps and the remaining 51,411 need three. That accounts for **all \(2^{18}\)** possible coordinate truth tables. Even allowing a global output complement, 11,654 of the \(2^{17}\) complement classes need three taps; the class of mask 181 is an example. Thus arity three is the exact unrestricted cost of transporting an arbitrary binary code to this chart. It is not a lower bound on arity for optimal distance codes.

**Optimal protection using just pairs.** For every distance \(1\le d\le26\), the following frame counts are exact even against *arbitrary binary encodings* of the 18 shapes, and all are attained here by XORs of at most **two** named cells.

| d | Optimal returned lengths in the same order |
|--|--|
| 1–6 | 5, 6, 8, 9, 11, 12 |
| 7–12 | 15, 16, 18, 19, 22, 23 |
| 13–18 | 26, 27, 30, 31, 33, 34 |
| 19–26 | 37, 38, 41, 42, 45, 46, 49, 50 |

For example, three wrong returned bits take 15 frames; twelve wrong bits and one marked erasure take 50. The requested distance is \(d=1+2f+e\) for f flips and e marked erasures. The claim is on the finite shape bank, not the full Gilbreath wall or raw-tap noise.

## Coding lower bounds and witnesses

At even distance d, sum the distances of all 153 word pairs. Each coordinate contributes at most \(9\cdot9=81\), so the length is at least \(\lceil17d/9\rceil\). At odd d, append parity, which gives even distance at least d+1, then use the preceding bound and subtract one. These bounds give the entire table except \(d=1,2,3,4\), where injectivity, one puncture, and disjoint radius-one balls give 5, 6, 8, 9, respectively.

For the long even distances use Hadamard orders \(16,20,24,28,32,36,40,44,48,52\). The generators are Sylvester 16 and 32, Paley type I over orders 19, 23, 27, 43 and 47, Paley type II over 17 and 25, and the tensor of order 20 with the binary Hadamard for order 40. The construction was executed directly using quadratic characters, with explicit fields \(\mathbb F_3[\theta]/(\theta^3-\theta-1)\) and \(\mathbb F_5[\phi]/(\phi^2-2)\), and checked for orthogonality before any coordinate selection.

- At order 16 keep sixteen rows and two complements. Non-antipodal rows are eight apart.
- At orders 20 through 32, normalize the first column to +1 by row signs, choose 18 rows, and puncture that common column.
- At orders 36 through 52, normalize the first column. Exactly half of the rows have any specified sign in the second column by orthogonality. Pick 18 with second sign +1 and puncture **both** constant columns.

The even distances are unchanged by these operations. Puncture one more column for the odd distances. Finally assign the codewords to physical shapes by a permutation and complement individual code coordinates when useful. A complement preserves every distance. Fixed witnesses in the replay place each returned column in the two-tap subset. Thus the amount of information that has to cross the channel is optimal even though the literal physical coordinate family is not universal. A third XOR input is needed only for the claim that *every possible coding coordinate* is available. As with the earlier [one-XOR compaction rule](https://github.com/eliottcassidy2000/math/blob/4e2e296e22e738c807f7afce65392bf336aa07ec/research/gilbreath_compacted_deletion_affine_repeated_columns_20261214.md), taking away address marks would change the problem.

## Exact finite replay

[The self-contained replay](https://github.com/eliottcassidy2000/math/blob/7c5b474f9beac384b3476c061186cee39e3d5e16/research/replay_gilbreath_homogeneous_59_universal_three_optimal_two_20261214.js) rebuilds the admissible shape bank. It represents each cell by its 18-bit column, forms the pair-XOR set, and adjoins a literal to the remaining pair masks. It also independently recovers each advertised one- or two-cell realization and checks every pairwise distance. Pass --taps to print the physical connector for every code.
