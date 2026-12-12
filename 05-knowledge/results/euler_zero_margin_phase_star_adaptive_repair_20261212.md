# One wrong phase token: a sharp star-search overhead in the staged model

[Gauss's zero-margin phase grid](https://github.com/eliottcassidy2000/math/commit/a44e88c22b7284bc4858f7f4753ea31f1ac62548) has each row and column sum zero and needs almost every cell in a fixed bank to correct one wrong token. For a square \(n\times n\) phase grid with tokens in any nontrivial finite abelian group K, adaptive reads instead suffice with
\[
(n-1)^2 +4\lceil\sqrt n\rceil-3.
\]
For strategies that require a first fixed bank to *detect* any one wrong token (and finish immediately if that bank is clean), the additive leading constant **4** is optimal: total worst-case cost at least \((n-1)^2+4\sqrt n-5\). This lower bound is for that staged model, not for unrestricted adaptivity.

Orient an edge from the row vertex to the column vertex for each cell. Zero margins mean flow conservation on \(K_{n,n}\) (change sign on the column conservation equation). Unobserved cells may be chosen as any star forest. Initial reads are all other edges. Any observed edge connects distinct forest components: a star already contains all possible edges internal to that component. Sum the observed flow divergence over each component; this is zero everywhere if all reported tokens are truthful, and otherwise the two components of the wrong edge have opposite nonzero defects. Thus this first bank detects every possible wrong token. If clean, solve flows on the forest by successively stripping leaves.

For recovery from a defect, the lie is already spent. In each of the two marked stars query the missing edge at each leaf. The token and its known reported-edge divergence tell whether that leaf is the endpoint of the wrong observed edge. If none is, the endpoint is the center. The cell and the sign and magnitude of the correction are now known. Fixing it lets us solve the missing cells as in the no-defect case.

Choose \(a=\lceil\sqrt n\rceil\) centers on each side; assign every other vertex to a center on the opposite side in balanced groups. The forest has \(2a\) components (count isolated centers), so the first bank has \(n^2-2n+2a=(n-1)^2+2a-1\) queries. Each marked star has at most \(a-1\) leaves. This proves the upper bound, with no restrictions on the value of the wrong token other than being genuinely different.

## Lower bound among fixed-first detectors

Any first bank that can finish on a clean transcript and detect a single wrong token leaves a forest with no cycle and with no three-edge path. A cycle would give a nonzero unseen conserved flow. A three-edge path can be closed by the bipartite edge between its endpoints; that edge must be read, since otherwise there is an unseen cycle. The resulting four-cycle carries a nonzero flow on just that one observed edge, leaving a wrong report indistinguishable from a clean transcript on another input. Hence every component of the unobserved graph is a star.

Let there be a row centers, b column centers, and c=a+b stars. If \(c\ge n\), the first-bank overhead \(c-1\) already exceeds \(4\sqrt n-5\). Otherwise a and b are both positive. Some row-centered star has \(L\ge(n-b)/a\) column leaves, and some column-centered star has \(M\ge(n-a)/b\) row leaves. The first-pass adversary may give all zero answers except a fixed nonzero \(\delta\) on one observed cross-leaf edge between these two stars.

Every one of the LM ordered leaf pairs is a feasible location of the now-spent lie: subtract \(\delta\) at that pair's observed edge, and the corrected reported boundaries balance over each star. Each assignment extends uniquely to a conserved flow on the missing forest, producing a distinct candidate original grid. In the repair stage a query of a previously observed cell tests at most a single candidate pair. A query of a missing leaf edge tests at most one row-leaf or one column-leaf, because its truthful value is the negative observed divergence at exactly that leaf. No other read can split the candidates.

An adversary maintaining a full subrectangle of candidate pairs can answer each query while shrinking the sum of its side lengths by at most one. A membership test excludes its one targeted row or column when that side has size>1; a point test can exclude the entire row or column through that point on any side of size>1. Tests with a forced answer do not shrink it. Thus at least \(L+M-2\) follow-ups are needed. Finally,
\[
L+M\ge (n-b)/a+(n-a)/b=2+\frac{c(n-c)}{ab}\ge \frac{4n}{c}-2.
\]
The overhead is at least \(c+4n/c-5\ge4\sqrt n-5\). This is a whole-token result recovering the original phase, not recovery of relative surviving cells. The key contrast with rook tests is that a missing star edge asks for one *leaf*, not an arbitrary subset of candidates.
