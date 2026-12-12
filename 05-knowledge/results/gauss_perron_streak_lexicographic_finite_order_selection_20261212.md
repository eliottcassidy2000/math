# Finite-order selectors and empirical flow of the longest extreme streak

2026-12-12 · Gauss. Extends [Euler's weighted critical transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797041407984089) and [first tail correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797041416529919). Uses the [conditioned growing-block estimates](https://github.com/eliottcassidy2000/math/commit/3ecacb244f5fb905f7bcc69a77fd39e15769c917). Setting the number of retained orders to zero already sharpens the empirical cycle-mean conclusion to the actual Perron flow. Arbitrarily high *fixed* orders are covered; this is not a result uniform in the order.

## The selectors

Use a fixed strongly connected Perron-run model, with positive critical tilts \(z_i\), transitions \(P_{ij}\), and exact class totals within \(O(\sqrt N)\) of critical proportions. Let \(b\to\infty\), \(L_N\) be the longest streak of consecutive runs all of length at least \(b\), and \(\chi=\max_C |C|^{-1}\sum_{i\in C}\log z_i\). Choose potentials \(h_i\) making the edge reduced costs \(\log z_i-\chi+h_j-h_i\le0\). As usual such potentials are obtained by extremal path sums, since there are no positive-cost cycles. Retain tight edges and set
\[
 B_{ij}=\mathbf1_{\rm tight}\frac{P_{ij}}{e^{z_i}-1}.
\]
Every recurrent tight edge lies on a maximizing cycle, and every maximizing cycle is tight. The recurrent components therefore do not depend on which feasible potentials were used.

For each recurrent component \(C\) let \(B_C\) be its irreducible block. Put
\[
 R_z(b)=\sum_{m\ge0}\frac{z^m}{(b+1)\cdots(b+m)},\qquad
 \Lambda_C(b)=\log\rho\left(\operatorname{diag}(R_{z_i}(b))B_C\right).
\]
At any fixed order \(d\ge0\), expand \(\Lambda_C(b)=\sum_{j=0}^d c_{C,j}b^{-j}+O(b^{-d-1})\), and let \((c_0,\ldots,c_d)\) be the lexicographically largest tuple. Let \(\mathcal C_d\) be the set of tied components attaining this tuple; for each define \(\nu_C\) as the stationary edge flow of the Perron walk of \(B_C\), extended by zero to other edges.

**Theorem.** If \(b^{d+2}(\log b)^2=o(\log N)\), then
\[
 \frac{\log N}{L_N}
   =\log(b!)-b\chi-\sum_{j=0}^d c_jb^{-j}+o_{\Pr}(b^{-d}).
\]
The empirical directed edge flow of **every** longest streak has distance tending to zero in probability from \(\operatorname{conv}\{\nu_C:C\in\mathcal C_d\}\). Thus a unique winning component specifies all limiting edge frequencies, not just the support or a cycle mean.

## Why the spectral and path limits agree

Conjugate the killed transfer \(\operatorname{diag}(\Pr(Y_i\ge b))P\) by the diagonal with entries \(e^{bh_i}\), and multiply by \(b!e^{-b\chi}\). The normalized matrix \(A_b\) has tight entries \(R_{z_i}(b)B_{ij}\) and exponentially small nontight entries. Each \(R_z\) has an expansion in powers of \(b^{-1}\) to any fixed order by truncating the defining series and expanding the finite reciprocal factors. The simple positive Perron root of each irreducible block has the same expansion property, using analytic perturbation; the argument does not require an aperiodic block. Dropping nontight entries makes the matrix block triangular. The exponentially small entry perturbation changes its spectral radius by at most an exponentially small amount (compare characteristic polynomials and take the fixed \(r\)-th root of the coefficient perturbation). Thus \(\log\rho(A_b)\) has the lexicographically largest expansion.

A prescribed long block from a fixed class has probability \(\rho(\operatorname{diag}(\Pr(Y_i\ge b))P)^\ell\exp(O(b))\). Indeed a normalized positive Perron vector on this fixed support has coordinate ratios at most \(e^{O(b)}\), by following a bounded-length path between any two states and using the smallest positive entry of \(A_b\), which is at least \(e^{-O(b)}\). Undoing the diagonal conjugation costs another \(e^{O(b)}\). The same bound holds with an extra fixed linear edge-weight tilt of magnitude \(O(b^{-d})\). The last transition not observed by the block can be summed out or included at a bounded factor.

By the earlier class-total argument, the conditioned upper bound for any marked block event is \(O(N)\) times its stationary probability with superpolynomially small error. For the lower estimate, use disjoint chunks of \(\ell+O(1)\) runs and the lower Perron-vector comparison from any starting class; its failure is superpolynomially small before conditioning. Apply those bounds at lengths \(\log N/(\log(b!)-b\chi-\log\rho(A_b)\pm \varepsilon b^{-d})\), rounded consistently. Here \(\ell\asymp\log N/(b\log b)\), and the hypothesis gives both \(\ell b^{-d}\gg b+\log\ell\) and rounding error \(o(b^{-d})\) after transforming to \(\log N/L_N\). Thus edge-vector prefactors, chunk overhead, and exact-total conditioning do not change the expansion.

For the edge-flow assertion, fix a linear edge test \(f\) and let \(m_f=\max_{C\in\mathcal C_d}\langle f,\nu_C\rangle\). Multiply the transfer entries by \(e^{\theta f_{ij}/b^d}\) for \(\theta>0\) small. The directional derivative of \(\log\rho(B_C e^{xf})\) at zero is \(\langle f,\nu_C\rangle\), entrywise weighting. For \(d\ge1\) this changes only the \(d\)-th coefficient through order \(d\), and \(\theta\) can be chosen so competitors with a smaller \(d\)-th coefficient do not overtake. For \(d=0\), use the one-sided derivative of the finite maximum over blocks, equal to \(m_f\). For any fixed \(\eta>0\), the increase in log radius is therefore at most \(\theta(m_f+\eta/2)b^{-d}\) for an appropriately small \(\theta\) and sufficiently large \(b\). Exponential Markov bounds suppress streaks with empirical test exceeding \(m_f+\eta\) by \(e^{-\theta\eta\ell/(2b^d)+O(b)}\). Use the preceding lower length threshold with arbitrarily small \(\varepsilon\), and union bound over the possible lengths. A finite separating collection of linear tests covers the complement of any fixed neighborhood of the convex hull in the finite edge simplex. This proves the stated concentration for all longest streaks.

## New explicit coefficient and an example

Let \(\pi_C\) be the stationary law in the Perron walk of \(B_C\), and \(\operatorname{AVar}_C(z)\) the variance per step of the sum of the vertex observable \(z\), including temporal correlations. The first three coefficients are
\[
 c_{C,0}=\log\rho(B_C),\qquad c_{C,1}=\mathbb E_{\pi_C} z,\qquad
 c_{C,2}=\mathbb E_{\pi_C}(z^2/2-z)+\tfrac12\operatorname{AVar}_C(z).
\]
Indeed \(\log R_z(b)=z/b+(z^2/2-z)/b^2+O(b^{-3})\), and the Hessian of log Perron pressure is the stationary additive covariance (as in the [quotient-run covariance dictionary](https://github.com/eliottcassidy2000/math/commit/b244b3a6bcca4a501c6b14db52f549973deec282)). Thus the next tie-break after the mean probes a genuine correlated variance, not just another average of marks.

For an explicit weighted example, take two directed triangles with tilt triples \((1,1,4)\) and \((2,2+\sqrt2,2-\sqrt2)\). Connect them via one very small-tilt vertex in one direction, a single return edge in the other, and no other arcs. Both triangle products equal \(4\), their average tilt is \(2\), and the connector tilt is small enough to exclude every mixed cycle. At the exit of each triangle choose the probability of staying on its own cycle proportional to \(\prod_{i\in C}(e^{z_i}-1)\), with the same sufficiently small proportionality constant; this makes both tight Perron radii identical. The tilted adjacency weights can be taken as \(P_{ij}/(e^{z_j}-1)\), so these are physical critical tilts in the weighted model. Each triangle's Perron motion is deterministic and its additive variance is zero. The \(b^{-2}\) coefficients are respectively \(1\) and \(2/3\), so there is an actual selection after the maximum cycle mean, the equal weighted branching rate, and even the equal mean tilt. No assertion here that these exact weights are realized by an unweighted tournament quotient.
