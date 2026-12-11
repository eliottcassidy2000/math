# A tree-sized LP for the ultrametric Dickman extreme

Dec 11, 2026. [Euler's arbitrary-cap routing theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796947738641899) expresses the optimal leading exponent for pair-specific shift budgets as a fractional cover over potentially **all** subsets of marks. After passing to the single-linkage ultrametric closure, the exponential block list is unnecessary. The exact exponent has a linear-number-of-constraints dual on the cluster tree, and a constructive cover without enumerating transversals.

Let \(\beta_{ij}\) now be the ultrametric caps, and let \(\mathcal L\) contain 1 and all distinct positive pair caps. For \(c\in\mathcal L\), let \(\Pi_c\) be the partition into clusters for the strict relation \(\beta_{ij}<c\). Each nonsingleton block C has cap \(c(C)=\min_{i\ne j\in C}\beta_{ij}\); singleton cap is 1.

## Dual: sum only the cluster maxima

With nonnegative mark weights \(w_i\), the complete cover dual constraints are equivalent to
\[
 c\sum_{B\in\Pi_c}\max_{i\in B}w_i\le1
 \qquad(c\in\mathcal L).
\]
Indeed every block of cap c is a partial transversal of \(\Pi_c\), so these inequalities imply all original ones. Conversely pick a maximum-weight mark from each cluster. This is a transversal with cap at least c, so its original inequality implies the displayed one. No enumeration of maximal blocks is needed.

Introduce one upper coordinate \(z_B\) for each distinct cluster of the dendrogram (including leaves). Enforce \(z_{\{i\}}=w_i\), the tree-edge inequalities \(z_{\rm parent}\ge z_{\rm child}\), and \(c\sum_{B\in\Pi_c}z_B\le1\). One can always set \(z_B\) to the actual maximum, so this is an exact linearization. There are only \(O(m)\) distinct clusters, edges, and distinct levels. Thus the dual has a linear number of variables and constraints, although the cut rows may have many nonzero entries. Maximize \(\sum_iw_i\theta_i\) as before.

## Primal: couple cluster marginals directly

At level c, let \(\lambda_c\) buy a mass of c-scale transversals and \(x_{ic}\) be the mass of mark i used in them. The exact equivalent primal is
\[
 \min\sum_c\lambda_c,\qquad
 \sum_c c x_{ic}\ge\theta_i,\qquad
 \sum_{i\in B}x_{ic}\le\lambda_c \quad(B\in\Pi_c),\qquad
 \lambda_c,x_{ic}\ge0 .
\]
A block from the old formulation gives a feasible partial transversal at its own level. In the reverse direction, for any \(\lambda_c>0\), choose in each cluster independently mark i with probability \(x_{ic}/\lambda_c\), leaving the cluster unused with the remaining probability. This couples the marginals into a distribution on partial transversals. Every realized block has actual cap at least c, so its actual coverage dominates that assigned mass. Empty transversals can be discarded. This proves equivalence and gives a direct recipe for constructing an optimal block bank. If rational parameters are used, the coupling can be made rational.

## Closed law for regular hierarchies

If the thresholds are all \(\theta\) and every partition \(\Pi_c\) has equal-sized blocks at its own level, the exact leading rate is
\[
 \frac{m\theta}{\max_{c\in\mathcal L} c\,|\Pi_c|}.
\]
Uniform dual weights give the lower bound. At a maximizing level, use uniform transversals; each mark is selected with probability \(|\Pi_c|/m\), so the single-level primal attains it. In particular for four marks in two equally close pairs with internal cap b and cross cap B, the rate is \(4\theta/\max(1,2B,4b)\). For unequal cluster sizes a single-level cover need not be optimal, which is exactly when the above tree LP retains information lost by an average-distance model.

This result optimizes the leading tail only. It uses the existing hierarchical CRT realization and gives no new finite-window error or linear-in-L correction.
