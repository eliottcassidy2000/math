# The sharp mixed-characteristic threshold for unequal Frobenius jets

December 10, 2026. Combine [Euler's mixed-characteristic equidistant packet threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796878423156189) and [Gauss's unequal-jet Ferrers spectrum](harmonic_unequal_multinode_jet_ferrers_tail_spectrum_20261210.md). The ramification threshold is unchanged when the Frobenius packets have unequal multiplicity.

Let \(O\) be a mixed-characteristic DVR with residue characteristic \(p\), normalized valuation \(v\), ramification index \(e=v(p)\), and equidistant nodes with gap valuation \(w>0\). Put \(q=p^a\), \(a\ge1\), and suppose the node lengths are \(q r_i\) for positive integers \(r_i\). Assume there are at least two nodes and \(N=\sum_i r_i\le p\) (this assumption is on divided jet lengths, not on the full matrix size). Let \(\Lambda\) be the list of unit-gap Smith orders of the good-characteristic interpolation problem with lengths \(r_i\): \(\max r_i\) zeros, and \(1,\ldots,N-1\) with the Ferrers tails omitted.

**Theorem.** The full \(qN\)-entry Smith spectrum is \(q\) copies of every \(qw\lambda\) for \(\lambda\in\Lambda\) **if and only if**
\[
 e\ \ge\ (p-1)p^{a-1}w.
\]
The condition is sharp for every fixed length profile satisfying the hypotheses, including unequal lengths.

## Digit normalization

Translate a node to zero and write \(x_i=\pi^w u_i\). Index column degrees as \(q\ell+r\) and derivative orders as \(qh+j\), with \(0\le r,j<q\). Extract the valuation weight \(qw(\ell-h)\) from each entry, where for a square minor the aggregate weight is taken as a product of column and inverse row powers. The resulting normalized entries are integral. In fact the entry is zero if \(\ell<h\); if \(j\le r\) integrality is immediate. If \(j>r\), each positive lower digit contribution to \(j-r\) forces a borrow in subtracting \(qh+j\) from \(q\ell+r\), and costs at most \((p-1)p^{a-1}\) in digit weight. The [Kummer valuation formula](https://www.math.mcgill.ca/darmon/courses/10-11/nt/Granville-appendices.pdf#page=13) and the hypothesized ramification pay \((j-r)w\).

Modulo \(\pi\) the normalized matrix is triangular by low digit: entries with \(j<r\) vanish, and the diagonal \(j=r\) is the usual reduced-length Hermite matrix on the distinct residues \(u_i^q\), by Lucas's binomial rule. This holds even at equality in the ramification threshold.

## Every determinantal divisor, not just the determinant

Let \(D(k)\) be the sum of the first \(k\) entries of the nondecreasing reduced spectrum \(\Lambda\). In any nonzero minor, choose a nonzero determinant term. Ignore the low digits and view its pairings as a coarse bipartite multigraph. Coarse columns \(\ell\) have degree at most \(q\). Coarse order \(h\) has at most \(q\,d_h\) incidences, where \(d_h=\#\{i:r_i>h\}\); distribute them into \(d_h\) vertices of degree at most \(q\). The resulting bipartite graph has maximum degree \(q\), so decomposes into \(q\) matchings (complete it to a regular bipartite multigraph and repeatedly apply Hall). Each matching is a valid coarse-order assignment and hence has weight at least \(D(k_b)\), by the combinatorial lower bound in the unequal-jet theorem. Summing over the \(q\) matchings and multiplying by \(qw\) gives a lower bound on the minor. For a prescribed total \(k=\sum_b k_b\), the minimum is when the \(k_b\)'s differ by at most one, since the increments of \(D\) are nondecreasing. This is exactly the sum of the first \(k\) terms of the proposed packet spectrum, with each term repeated \(q\) times.

To attain the bound, choose each low-digit block's rows and columns from a coarse optimal minor of size \(k_b\). They exist for *every* \(k_b\) without genericity since \(N\le p\). Select the same number of row and column indices in each low digit. The normalized minor is then block triangular on reduction, with those full-rank coarse minors on the diagonal. Its determinant is a unit and its extracted weight is the lower bound. Hence every Smith order is obtained.

## The first obstruction when ramification is too shallow

Translate a longest node (divided length \(A=\max r_i\)) to zero, and let \(B\) be the longest divided length among the other nodes. The \(qA\) rows at zero split off the first \(qA\) degree columns by unit pivots; the remaining high-degree entries are unchanged. In the reduced packet formula the smallest positive order is \(qw(A-B+1)\). This is the first slot after the top part of the Ferrers diagram where only one jet is available.

At a node of length \(qB\), take column degree \(qA\) and derivative order \(q(B-1)+(p-1)p^{a-1}\). Its binomial coefficient has exactly one borrow: the highest of the \(a\) low digits borrows from the coarse digit, and \(B-1\le A-1<p\) allows the coarse subtraction without another borrow. Therefore the entry of the residual matrix has valuation
\[
 e+\left(q(A-B+1)-(p-1)p^{a-1}\right)w .
\]
Below the threshold this is strictly smaller than the proposed first positive order. It cannot be concealed by other nodes or other jet lengths. This proves the necessity and identifies the exact row that witnesses the first bad carry.
