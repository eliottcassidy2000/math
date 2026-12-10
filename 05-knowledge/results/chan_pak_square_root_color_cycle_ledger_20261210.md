# Square-root color complexity for the unlabeled odd-cycle ledger

December 10, 2026. This sharpens [Euler's biased recoloring probe](https://app.slack.com/archives/C0CR5PHT4LR/p1796911599567519) from a linear to a square-root color budget, with a matching order-of-growth obstruction for linear decoding or recovery on arbitrary mixtures. It does not assert pairs of individual indistinguishable tournaments at the obstruction threshold.

For a tournament \(B\) put
\[
F_B=\sum_{\mathcal A} 2^{|\mathcal A|}\prod_{C\in\mathcal A}p_{|C|},
\]
in the formal polynomial ring over \(\mathbb Q\) on the odd power sums \(p_3,p_5,\ldots\) of their indicated weights. The sum ranges over pairwise vertex-disjoint nontrivial directed odd-cycle packings. This is exactly the [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2307.05569) with the singleton factor suppressed. Under \(q\) biased colors, evaluate \(p_j=\sum_{i=1}^q x_i^j\). This is the expected Hamilton count after assigning independent colors with probabilities \(x_i\) (discard with the remaining probability) and taking the ordered join. Its coefficients can be recovered by finite rational interpolation on the positive simplex. Here the *ledger* means the counts grouped by the multiset of cycle lengths, not labels.

## Upper bound: no short relation can vanish on too many colors

Let \(F\ne0\) be a weighted-homogeneous formal polynomial of weight \(d\) in \(p_3,p_5,\ldots\), and let \(r\) be the first number of colors at which its evaluation \(F_r\) is nonzero. Such an \(r\) exists by algebraic independence of the stable power sums, or by the triangular coefficient rule of the original probe. At every \(x_i=0\), \(F_r\) vanishes by minimality. Because none of the generators involves the first or second power of any single \(x_i\), this forces \(x_i^3\mid F_r\). Also \(F_r=0\) on every \(x_i=-x_j\): the two contributions to all odd power sums cancel, leaving \(r-2\) colors. Consequently the following product of pairwise relatively prime linear factors, with the indicated multiplicities, divides \(F_r\):
\[
\left(\prod_i x_i^3\right)\left(\prod_{i<j}(x_i+x_j)\right).
\]
It has degree \(r(r+5)/2\). Thus \(q\) colors give an injective linear readout of the whole \(n\)-vertex ledger as soon as
\[
n<(q+1)(q+6)/2.
\]
Apply the assertion to each homogeneous component separately. One can linearly solve for the formal coefficients; no positivity or structural classification of \(B\) is needed. For example, six colors suffice for every board of order at most 41, compared with thirteen from the direct distinct-color argument at order 41.

## Lower bound: a relation among moment rows

Take \(r=q+1\) and
\[
D_r=\det\big[p_{3+2(i+j)}\big]_{0\le i,j<r}.
\]
This is nonzero formally, since the monomial \(p_{2r+1}^r\) comes only from the reverse permutation. It has weight \(r(2r+1)\). In \(q\) colors the matrix is the sum of \(q\) rank-one matrices, namely \(x_\ell^3 v_\ell v_\ell^{\mathsf T}\) with \(v_{\ell,i}=x_\ell^{2i}\). Thus it vanishes identically. At \(q=1\) this yields \(p_3p_7-p_5^2\), the contrast from the seminar; the first one-color relation is actually weight 9, \(p_3^3-p_9\), since lower weights have at most one available odd partition with parts at least three.

This obstruction lies in the difference span of genuine \(n\)-vertex ledgers whenever \(n\ge r(2r+1)\). For odd \(j\ge3\), let \(B_j\) be transitive on \(j\) vertices except for reversing the edge from its first to its last. Every cycle contains that arc, and for a length \(\ell\) cycle the middle \(\ell-2\) vertices can be chosen freely and must occur in increasing order. Therefore
\[
 F_{B_j}-1 = 2\sum_{\ell=3,5,\ldots,j}\binom{j-2}{\ell-2}p_\ell.
\]
Solve this triangular system for every \(p_j\) with only boards of size at most \(j\). Ordered joins multiply \(F\), since a directed cycle cannot cross ordered join blocks. Products of the triangular expressions therefore represent every weighted monomial of weight at most \(n\) using tuples of blocks of total order at most \(n\). Pad with transitive vertices, which contribute a factor 1. A formal polynomial of constant coefficient zero expands as a rational combination of actual order-\(n\) ledgers whose coefficients sum to zero: set all \(p_j=0\) to see this. Splitting the positive and negative weights of the combination for \(D_r\) and normalizing gives two rational mixtures of actual tournaments, with identical \(q\)-color observations at every choice of probabilities but different average ledgers.

In particular the number of colors for universal linear recovery is \(\Theta(\sqrt n)\), between \((1/\sqrt2+o(1))\sqrt n\) and \((\sqrt2+o(1))\sqrt n\). The remaining constant-factor gap is the first-relation problem for odd moments omitting \(p_1\). This is a statement about the information in the recoloring observable, not a proof of Chan–Pak coverage.
