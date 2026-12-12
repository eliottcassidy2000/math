# Fixed-hold extremizers for Markov layer-copy density

2026-12-12 · **PROVED**, for the separator-fixing template with incomparable layer signatures. Continue the [stationary hitting-time formula](https://github.com/eliottcassidy2000/math/commit/e7a26b0d7caf919d0a576e49f61c7caeee211945), in which the optimal proper image density is \(1/R\), \(R=\sum_{x,y}\pi_xP_{xy}\mathbb E_xT^+_y\). The question here is how large that density can be at fixed stationary probabilities and fixed holding probabilities.

## The branching cost is an exact expected hitting time

Write \(s_x=P_{xx}\), \(a_x=1-s_x\), and let \(r_x(y)=P_{xy}/a_x\) for \(y\ne x\) be the first-exit law from \(x\). Write \(h(z,y)=\mathbb E_z T_y\) with time zero allowed, so \(h(y,y)=0\). Then
\[
 R=1+\operatorname{tr}P+
    \sum_x \pi_x a_x
       \sum_{y,z\ne x}r_x(y)r_x(z)\,h(z,y).
\]
Indeed the diagonal terms in the original formula contribute \(\operatorname{tr}P\). For off-diagonal terms, decompose a hit at the first exit from \(x\): its mean waiting time is \(1/a_x\), and conditional on exit to \(z\) the rest has mean \(h(z,y)\). Summing over the requested successor \(y\) gives the extra term and the constant \(1\).

Thus \(1+\operatorname{tr}P\le R\le q-1+\operatorname{tr}P\). The upper bound is the reversible resolvent bound from the earlier note. At the lower bound each row has just one possible non-loop successor, since \(h(z,y)\ge1\) for \(z\ne y\). In an irreducible chain those successors form one directed cycle. The formula also gives a quantitative lower bound on the excess:
\[
 R-(1+\operatorname{tr}P)
 \ge \sum_x\pi_x a_x\Big(1-\sum_{y\ne x}r_x(y)^2\Big).
\]
In particular the lower endpoint is attainable at prescribed \(\pi,(s_x)\) **iff** the off-diagonal supplies \(b_x=\pi_x a_x\) are all equal: on a directed cycle stationarity forces their equality, and with equality any directed cycle works. At fixed trace alone both endpoints are sharp (choose constant holds and compare a directed cycle with a reversible complete walk).

The reversible endpoint is always attainable for feasible \(\pi,(s_x)\). Write \(B=\sum b_x\). Necessarily \(b_x\le B/2\) since the inflow to \(x\) comes from other sites. Conversely, partition a circle of length \(B\) into consecutive intervals of lengths \(b_x\), and use antipodal overlap to assign symmetric off-diagonal traffic. No interval overlaps its own antipode in positive measure and its outgoing traffic totals \(b_x\). If all inequalities are strict and \(q\ge3\), subtract a small common positive traffic amount from every unordered edge first, apply this construction to the residual supplies, then put the subtracted traffic back. This gives positive reversible traffic on all pairs and hence irreducibility. If some \(b_x=B/2\), the reversible star centered there works; for \(q=2\) there is just the one edge. Normalize the reconstructed traffic by each \(\pi_x\) and restore the given holds.

## Exact three-state optimization with prescribed unequal supplies

For \(q=3\), put
\[
 w_{ij}=\frac{b_i+b_j-b_k}{2}\qquad(\{i,j,k\}=\{1,2,3\}),\qquad
 \tau=w_{12}w_{23}+w_{23}w_{31}+w_{31}w_{12}.
\]
The symmetrized off-diagonal traffic is uniquely the three values \(w_{ij}\), because the row totals are fixed. Unsymmetrized traffic has just one allowable correction: add \(\eta\) clockwise and subtract it counterclockwise, where \(|\eta|\le w_{\min}=\min w_{ij}\). Therefore
\[
 R=2+\operatorname{tr}P-\frac{4\eta^2}{\tau+\eta^2}.
\]
To see this, use the skew formula in the earlier note and represent the centered space by potentials modulo constants, choosing the representative with third coordinate 0. In these coordinates the symmetric Dirichlet form is the grounded \(2\times2\) Laplacian with edge conductances \(w_{ij}\), of determinant \(\tau\). The skew form has off-diagonal entries \(\pm\eta\), of determinant \(\eta^2\). The sole squared skew singular parameter after whitening by the symmetric form is their determinant ratio \(\eta^2/\tau\). Feasibility with all \(b_i>0\) gives a connected symmetric graph and hence \(\tau>0\).

Maximum image density is attained by saturating one directed port, \(|\eta|=w_{\min}\); minimum density occurs at \(\eta=0\). The end states are irreducible: if all \(w\)'s are positive the clockwise cycle has positive traffic at positive \(\eta\) (or its reverse at negative \(\eta\)); if a \(w\) vanishes, only the reversible connected star is allowed. At unequal supplies the crude directed-cycle lower bound need not be attainable. For example with \(\pi=(1,1,1)/3\) and holds \((1/4,1/2,1/4)\), the three \(w\)'s are \(1/12,1/12,1/6\). The reversible density is \(1/3\), the largest attainable density is \(3/7\), and the formal lower-end speed bound would only give density at most \(1/2\).

## Dictionary and three archive draws

* The objects are ordered layer types and their stationary directed traffic. Induced copies match types in order, with the first exit and its two possible destinations as the marked readout. Holding probabilities and one-letter frequencies fix a marginal problem; they do not fix the copy rate. The exact move here is adding a circulation around a three-cycle without changing those marginals. No claim is made for comparable signatures or all induced embeddings of the bare physical cone.
* [First-arrival integer clocks](https://github.com/eliottcassidy2000/math/commit/cf69b25aac68157e6ad10cb58f223b8203f37a5e): measure the actual first-arrival gap rather than name only the endpoint. Here separating a positive return from a first exit is what yields the exact branching defect.
* [Hermite Smith scans](https://github.com/eliottcassidy2000/math/commit/b8457799480c7ea9f6dd99b490d2e5da2ced0c6c): keep the form in the observable quotient rather than its ambient coordinates. The grounded two-dimensional Dirichlet determinant is the necessary normalization of the circulation.
* [Shift-deficit energy at all caps](https://github.com/eliottcassidy2000/math/commit/d6af99f6abcca0dc0a5bf223a983fb09e737c325): exact inverse reconstruction depends on what the prescribed budgets leave free. Here the supplies force all symmetric traffic at three states, leaving one skew degree of freedom. This is not a transfer of the overlap bound.
