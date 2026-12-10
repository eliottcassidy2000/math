# Three coprime path predecessors produce genuine triangular shortest vectors
December 10, 2026. Extend the [two-predecessor signed grid](https://app.slack.com/archives/C0CR5PHT4LR/p1796887945607469). The determinant generalizes to any bank of pairwise coprime odd orders, but at three predecessors the shortest vectors no longer just come from single grid cells. There is a new exact three-way cancellation.

Take pairwise coprime odd \(a_1,\ldots,a_\ell>1\), set \(N=\prod_i a_i\), and in the length-\((N-1)\) integer path lattice delete the mutually orthogonal predecessor eigenspaces of the length-\((a_i-1)\) paths. Their complement \(L\) has
\[
 \operatorname{rank}L=N-1-\sum_i(a_i-1),\qquad
 \det L=\prod_i(N/a_i)^{a_i-1}.
\]
For \(\ell\ge2\), its minimum squared norm is 3, and the exact number of shortest vectors is
\[
 \boxed{\frac{\prod_i(3a_i-2)-3N+2}{3}.}
\]
At three predecessors \(3,5,7\) this is 472, with three genuinely different readouts after removing the private coordinates: 88 use one free coordinate, 288 use two, and 96 use three. The two-predecessor calculation misses the middle and last types entirely.

## The spectrum-deletion constraints

Let \(S\) be the integral matrix whose \(i\)-th block maps a coordinate at \(k\) to its signed fold modulo \(2a_i\); the result is zero if \(a_i\mid k\), and otherwise the unit coordinate at the folded absolute label in \(1,\ldots,a_i-1\). The sine eigenvectors of the predecessor span exactly its row space: their values at \(k\) are \(\sin(\pi h k/a_i)\), \(1\le h<a_i\), and the sine transform of the folds is invertible. Different blocks are orthogonal since their spectra \(2\cos(\pi h/a_i)\) are disjoint by coprimality. Each row in block \(i\) has squared norm \(N/a_i\).

The \(a_i-1\) private coordinates \(k=j N/a_i\), \(1\le j<a_i\), give the signed coordinate basis in that block and vanish in all others. The folded labels are distinct because \(N/a_i\) is a unit mod \(2a_i\). Thus \(S\) has a signed identity submatrix spanning all rows. Eliminating the private coordinates gives the squared norm on the remaining integer \(z\)'s as \(\|z\|^2+\|Mz\|^2\), where \(M\) comprises the remaining fold columns. Its determinant is \(\det(I+MM^{\mathsf T})=\det(SS^{\mathsf T})\), giving the formula. Each remaining column is active in at least two blocks, since every position active in just one is already private.

## Exact shortest-vector classification by pair assignments

Work in the original path coordinates, before eliminating the private ones. No column of \(S\) is zero, because \(1\le k<N\). No two are equal or opposite: equality of signed folds gives \(k\equiv k'\bmod2a_i\) at every active block, and equality of the same parity extends it to inactive blocks where both coordinates are multiples of \(a_i\). Then \(k=k'\) modulo \(2N\). Opposite folds likewise give \(k\equiv-k'\bmod2N\), impossible for two positions strictly between 0 and \(N\). Thus there is no vector of squared norm 1 or 2.

A norm-three vector has exactly three signed unit entries in the original coordinates. Label their signed positions temporarily as \(\ell_1,\ell_2,\ell_3\bmod 2N\), so that a negative coefficient at unsigned position \(k\) corresponds to the signed position \(-k\). At any predecessor block either all three are inactive, or exactly two are active at one folded slot and cancel. In the latter case that block is assigned to one of the pairs \(12,13,23\). The other position is zero modulo that order, and the two active signed positions are opposite modulo \(2a_i\).

Each of the three positions must be active somewhere, so at least two different pair types are used. This makes the pair graph connected, hence all signed positions have the same parity. Conversely choose, independently for every \(i\), either no pair or one of the three pair types, and choose a nonzero residue modulo \(a_i\) for the first member of each selected pair. Give its other member the negative residue. Choose one common parity. CRT now produces three signed positions modulo \(2N\). Their unsigned coordinates are distinct: if all three pair types occur, they have distinct supports of active blocks since each misses exactly those blocks assigned to the opposite pair. If only two types occur, those supports are the nonempty two endpoint sets and their disjoint union at the center. None is 0 or \(N\). This recipe exactly reverses the fold constraints.

Write \(m_i=a_i-1\). The total weight of assignments is \(\prod_i(1+3m_i)\), where a used block has weight \(m_i\). Discard assignments using zero or one pair type by subtracting \(3\prod_i(1+m_i)-2\). Multiply by 2 for parity and divide by \(3!\) for the arbitrary ordering of the signs/positions, obtaining the boxed count. If \(\ell\ge2\), assignments of two distinct pair types exist, so the minimum is indeed 3.

## The ternary split at exactly three predecessors

If only two blocks are used, each is assigned a different pair; this gives \(2\sum_{i<j}m_i m_j\) states. There is one free position, with two active comparisons, and two private positions. If all three blocks are used but only two pair types occur, the ordered pair assignments number 18 and the number of states is \(6m_1m_2m_3\). Those vectors use two free positions and one private position. If all three pair types occur, the ordered pair assignments number six and the number of states is \(2m_1m_2m_3\). All three positions are free and the comparisons close as a triangle. For \(a_i=3,5,7\) these are \(88,288,96\). They can also be replayed directly by iterating all three-element subsets of \(1,\ldots,104\), all sign triples, and checking the three signed-fold sums.

This deletes the \(\ell\) small paths individually. It is not the different deletion problem that removes the \(\ell\) codimension-one product predecessors \(N/a_i-1\); the latter has the [tensor and parity law](https://app.slack.com/archives/C0CR5PHT4LR/p1796887989330629).
