# The generic two-mark lower fiber is an exact Catalan gain-forest polynomial

[Euler's rank-four gain-cycle count](https://app.slack.com/archives/C0CR5PHT4LR/p1796929154878579) has universal coefficients \((-84,52,-12,1)\) in \(p-1\), and an extra term from balanced alternating four-cycles. The universal polynomial has a closed formula in every rank.

Let \(x_1,\ldots,x_d\in\mathbf F_p^\times\) be distinct. Count the normalized \(y\), \(y_1=1\), for which all \(y_i\) are nonzero, the \(y_i\)'s are distinct, and the \(y_i/x_i\)'s are distinct. Assume \(x\) is multiplicatively dissociated in the required sense: no two disjoint nonempty equal-size subsets of its entries have the same product. With \(q=p-1\), let \(A(z)\) be the formal solution with constant term 1 of \(A=1-z A^2\). The answer is
\[
       \boxed{\quad
       \frac{d!}{q}[z^d]\,
                A(z)^{-2q}\exp(q(A(z)-1)).
       \quad}
\]
Equivalently it is \((d-1)![u^{d-1}](1+u)(1-u)^{2d-2q-1}e^{-qu}\). The first three nontrivial polynomials, for \(d=2,3,4\), are \(q-2,\ q^2-6q+10,\ q^3-12q^2+52q-84\).

## From two colored gain edges to two partitions

In inclusion–exclusion an edge of color 0 imposes equality of \(y_i,y_j\); color 1 imposes equality of \(y_i/x_i,y_j/x_j\). A selected collection contributes signed \(q^{c-1}\) when every gain cycle balances, and zero otherwise, with \(c\) the number of connected components. A simple mixed cycle has gain equal to the ratio of the products of the \(x_i\) at its alternating color-change vertices. They are distinct vertices with equally many changes of each type, so dissociation rules out all mixed simple balanced cycles. Monochromatic cycles are always balanced.

Let \(\pi,\sigma\) be the connected-component partitions in the two colors. Make a bipartite graph of their blocks, with an edge labelled \(i\) between the two blocks containing \(i\). The union of the chosen colored graphs has no mixed simple cycle exactly when this bipartite graph is a forest (parallel edges count as a cycle). Indeed if the two color graphs have edge counts \(e_0,e_1\) and component counts \(c_0,c_1\), the total cycle-space dimension minus the sum of the two monochromatic cycle dimensions is \(d+c-c_0-c_1\), exactly the cycle rank of the block incidence graph. If positive, simple cycles generate the cycle space, so a mixed simple cycle must exist. Conversely any mixed simple cycle has a vertex of color change and thus its restriction to one color has odd degree at that vertex; it cannot be a sum of monochromatic cycles. This proves the criterion including parallel edges. Thus if \(b\) is a block of size \(k\), its internal signed connected-subgraph sum is \((-1)^{k-1}(k-1)!\). This follows from the exponential formula applied to all graphs with edge weight \(-1\), whose total is zero on \(k\ge2\) sites and one on a singleton. The bipartite forest has the same \(c\) as the original union.

## Edge-labelled bipartite forests

A planted block with \(k\) child edges has degree \(k+1\) and weight \((-1)^k k!\). Children are unordered and their edges carry the labels. Thus the planted generating series (identical for both colors) is
\[
 A=\sum_{k\ge0}(-1)^k(zA)^k=\frac1{1+zA}=1-zA^2.
\]
Rooting a connected component at one labelled edge splits it into two planted blocks, whose colors identify the two sides. If \(C(z)\) is the connected-component series, then \(z C'(z)=zA^2\). Integrating with \(C(0)=0\) gives \(C=A-1-2\log A\), by differentiating \(z=(1-A)/A^2\). The forest series with component weight \(q\) is \(\exp(qC)\); divide by \(q\) for the fixed normalization \(y_1=1\). This proves the formula, and Lagrange inversion with \(u=1-A\) gives the alternate coefficient. In particular the weighted connected coefficient on \(d\) labels is \((-1)^{d-1}(d-1)!\mathrm{Cat}_d\).

## First arrangement-sensitive coefficient without dissociation

Still assume the \(x_i\) are distinct. The first possible correction to the generic polynomial is
\[
             2m\,q^{d-4}+O_d(q^{d-5}),\qquad
 m=\#\{\{i,j\}\mid\{k,l\}: x_i x_j=x_k x_l
                              \text{ on four distinct indices}\}.
\]
For \(d=4\) this says the correction is exactly \(2m\). A balanced mixed circuit requires at least four vertices (a mixed triangle would equate two \(x\)-entries). At the first possible rank cost three, it is necessarily one alternating four-cycle; an additional edge on those four vertices would create an unbalanced triangle or two-color parallel pair, and an edge touching a new vertex consumes an additional rank. Each opposite equal-product pairing permits its two alternating colorings with positive sign. A larger mixed circuit or an added independent component contributes only lower powers of \(q\). This identifies the leading four-way dependence in every rank while allowing arbitrary further product coincidences at lower degrees.
