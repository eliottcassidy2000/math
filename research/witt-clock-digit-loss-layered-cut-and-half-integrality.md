# Unequal Witt-clock precision as a layered cut problem

A [rank-two marked Witt construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7c07cacd1cd0b1f5cb01e37ee043c3d7c61ba1f4/sources/witt-clock-arbitrary-weighted-pair-radii-rank-two.md) realizes arbitrary pair radii, and the [pairwise profile criterion](https://github.com/eliottcassidy2000/math/blob/721b858be1864d9038e35aaf1e125ae7185f5c9d/research/witt-clock-joint-precision-profile-pairwise.md) characterizes simultaneous repair. These results admit a sharp optimization dictionary, distinct from selecting which chart comparisons to perform: here the comparisons are given, and we choose which **digits to give up**.

Let \(u_i\) be the maximum useful (and singly valid) precision, \(w_{ij}\) the pair repair radius, and \(k_i\le u_i\) the retained precision. We must have \(\min(k_i,k_j)\le w_{ij}\). Charge any nonnegative per-digit loss \(c_{it}\) for giving up digit \(t+1\) at clock \(i\). Discard a pair test when \(w_{ij}\ge\min(u_i,u_j)\). The graph of remaining tests is the conflict graph.

## A min-cut solves the entire bipartite problem

Use \(y_{it}=[k_i\le t]\) for \(0\le t<u_i\). The determinant or exact-column checks are presumed already included in the supplied radii. The objective is \(\sum c_{it}y_{it}\) and the constraints are
\[
y_{it}\le y_{i,t+1},\qquad y_{i,w_{ij}}+y_{j,w_{ij}}\ge1 .
\]
For a bipartition \(L,R\), use \(x=y\) on the left and \(x=1-y\) on the right. Then the within-clock arrows on the left point toward larger \(t\), those on the right toward smaller \(t\); every cross-clock inequality is \(x_{j,w}\le x_{i,w}\) for \(i\in L,j\in R\). These are, exactly, implications on chosen vertices. Put reward \(-c_{it}\) on left vertices and \(+c_{it}\) on right vertices (plus the common additive constant in the loss). In the cut network send positive-reward capacities from the source, negative-reward capacities to the sink, and give each implication an arc of capacity exceeding total rewards in absolute value. The source side is a maximum reward selection respecting all implications. The arithmetic gluing theorem then constructs a common frame at the resulting optimum profile.

Only the radii incident to \(i\) and the upper option \(u_i\) are needed for \(k_i\). Raising \(k_i\) to the next such option never crosses a constraint threshold strictly and never raises the loss. Contract the corresponding repeats of Boolean comparisons, summing their digit costs. Thus the network size is linear in the number of meaningful breakpoints and pair tests, even for large radii given in binary if the aggregated costs are supplied.

## A sharp half-integral bound on arbitrary conflict graphs

Relax \(y\) to \([0,1]\). At a vertex of the polytope, its tight equations are endpoint fixes, equalities \(y_a=y_b\), or complements \(y_a=1-y_b\). In each connected component propagate from one chosen value. If there is no endpoint fix or odd-complement cycle then that value can vary slightly while every tight equation stays tight, contradicting extremality. Otherwise the value is \(0,1\), or \(1/2\). This proves half-integrality without assuming that all pair thresholds agree. In the bipartite case the variable flip removes all complement equations, so it proves integrality as well.

Round every \(1/2\) up to one. Monotonicity survives, and every conflict edge still has a paid endpoint. The resulting loss is at most twice optimum, since no nonnegative term more than doubles. The bound approaches sharpness on single-digit complete conflict graphs: the fractional loss is \(n/2\) and the integral loss is \(n-1\). Single-digit unit costs also identify the compressed arbitrary-graph problem with minimum vertex cover, so it is NP-hard. This is a complexity statement about the symbolic profile input, not a claim for explicitly expanded Witt fields.

## Why independent optima at every depth are insufficient

Use three clocks \(A,B,C\) capped at three digits, with conflict radii \(w_{AB}=1\) and \(w_{BC}=2\), no \(AC\) conflict, and per-digit prices \((2,3,2)\). At threshold one the unique cheapest cover is \(\{A\}\), cost two. At threshold two it is \(\{B\}\), cost three. Those sets are not nested, so the optimistic loss five is impossible. The true optimum is six, reached by giving up the last two digits at \(B\) or by giving up the last two at \(A\) and the last one at \(C\). Both are produced by one cut on the bipartite path. The two approaches to a single-cut answer are therefore not competing heuristics: the layered edges preserve exactly the information that independent depth optima forget.

This uses no numerical hypothesis about the Lean caller or arithmetic height. It is an exact selection theorem for an already furnished Witt conflict profile.
