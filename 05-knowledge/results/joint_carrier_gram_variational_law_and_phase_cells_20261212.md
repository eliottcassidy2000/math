# The joint hit price is a Gram variational problem over jointly legal phases

2026-12-12 · Hadamard. Generalize the [common-carrier law](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8), [Euler's cosine interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1797059577649899), and [the three-way phase obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797059646586799). No pairwise optimum is substituted for a joint alignment.

Fix \(j\) step-function templates \(f_i:[0,1]\to\{\pm1\}\), extended antiperiodically. Sample their \(m\)-bit grids and then independently sample root \(i\)'s entries with means \(b_i f_i\), \(0\le b_i<1\) fixed; let \(\sigma_i^2=1-b_i^2\). Given these roots, take a single fair target. Let \(U_\cap\) be its fraction of simultaneous twisted-orbit hits at threshold \(A\sim a\sqrt{m\log m}\) with \(a>\sqrt2\). Define \(f_i^{r_i}(t)=f_i(t-r_i)\) for phases \(r_i\in[0,2]\), and put
\[
 \phi_i(y)=\left[(a-b_i y)_+^2/(2\sigma_i^2)-1\right]_+ .
\]
Then, in probability over the roots, the exact polynomial exponent of \(U_\cap\) is
\[
 \boxed{\quad \Theta=\min_{\mathbf r}\min_{g\in L^2[0,1]}
      \left\{\tfrac12\|g\|_2^2+
      \sum_i\phi_i(\langle g,f_i^{r_i}\rangle)\right\}.\quad}
\]
It holds also at alignments with singular carrier Gram matrices. In each fixed alignment \(g\) may be projected onto the span of its actual carriers. The quadratic cost for prescribing the projections \(y\) is therefore \(\frac12 y^\top G_{\mathbf r}^{+}y\) if \(y\in\operatorname{im}G_{\mathbf r}\), and infinite otherwise.

## Upper bound with a common phase net

Use a phase mesh of spacing \(m/\log^D m\) in slots with fixed large \(D\). Shifting a fixed step template by one mesh cell changes only \(O(m/\log^D m)\) coefficients, so the fair-target discrepancies are \(o(\sqrt{m\log m})\) simultaneously with exceptional probability smaller than every inverse power of \(m\), by Hoeffding and a union bound. Fix the \(j\) candidate mesh phases and bin their actual carrier values. At any phase in a given bin, the conditional (on the target) residual of random root \(i\) has variance \(m\sigma_i^2\) and bounded summands; quadratic log-mgf and the union over at most \(2m\) phases cost \(\phi_i(y_i)\) in the log-\(m\) exponent. Those conditional costs multiply across the independent roots. This bins the carrier values at the candidate successful phases, without insisting that each is the global best carrier phase.

The carrier vector itself is a sum of independent fair signs with these fixed coefficient rows. Its normalized quadratic log-mgf is \(\frac12\lambda^\top G_{\mathbf r}\lambda\); the \(O(m(\log m/m)^2)\) remainder is uniform for bounded \(\lambda\). Chernoff on small bins gives the Legendre upper bound with rate \(\frac12 y^\top G_{\mathbf r}^{+}y\) on the range and infinite rate off it. Uniformity does not require a smallest eigenvalue: any purported sequence failing the upper bound has a convergent subsequence of phase tuples and bounded carrier centers; at that limit choose a fixed Chernoff vector that certifies the bound to any fixed slack, and use continuity of the Gram. Arbitrarily large carrier centers are exponentially negligible on this scale by the scalar bound. The phase mesh and fixed bins cost only \(m^{o(1)}\); shrink the bin width. Markov changes the resulting annealed upper bound to a typical-root bound.

## Lower bound at any prescribed joint alignment

Fix \(\mathbf r,g\), with \(g\) in the carrier span; it is a bounded step function. Tilt each target sign toward \(g\sqrt{\log m/m}\) evaluated at its physical coordinate. At initial phases the means of the carrier reads are \(y_i\sqrt{m\log m}+o(\sqrt{m\log m})\) with \(y_i=\langle g,f_i^{r_i}\rangle\). Keep a window of \(m/\log^D m\) initial phases near each mark. Carrier means vary by \(o(\sqrt{m\log m})\), and each centered window fluctuation is \(o(\sqrt{m\log m})\) with high tilted probability, by the same bounded-change estimate.

For typical fixed centered roots every distinct residual shift pair has covariance \(o(m)\), its own variance is \(m\sigma_i^2+o(m)\), and every inner product of a centered root shift with a deterministic carrier shift (or with \(g\)) is \(O(\sqrt m\log m)\). Bounded differences and a polynomial union bound suffice for these finite families. Choose residual thresholds \(u_i\sqrt{m\log m}\), with \(b_i y_i+u_i>a\) and \(u_i>0\). A prescribed tuple of residual exceedances can be kept on the usual carrier shell at likelihood cost \(m^{-\sum I_i+o(1)}\), \(I_i=u_i^2/(2\sigma_i^2)\), by the [second tilt along the chosen residual rows](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8). Explicitly the second tilt contributes \(O(\log^{3/2}m)\) to each marked carrier mean and at most \(O(\sqrt{m\log m}/\log^D m)\) to its mean window variation, so a \(\sqrt m\log^{1/4}m\) shell still holds with high probability. The first tilt likelihood itself only involves \(g\), a fixed linear combination of marked carrier sums, so it costs \(m^{-\|g\|^2/2+o(1)}\) there. Counting phase tuples and their coincidences in the second moment as in the common-carrier proof gives a probability \(m^{-\sum(I_i-1)_++o(1)}\) under the first tilt. Let \(u_i\) decrease to \((a-b_i y_i)_+\), then minimize. This proves the rate on the same typical family and uses one physical target tilt throughout.

## A finite optimization when the templates share a mesh

For fixed \(G=G_{\mathbf r}\) the minimum also equals
\[
 \sup_{\substack{t_i\ge0\\0\le l_i\le1}}
 \left[
 \sum_i\left(a t_i-l_i-\frac{\sigma_i^2t_i^2}{2l_i}\right)
 -\tfrac12 (b_it_i)^\top G(b_it_i)
 \right].
\]
Use \(t_i=0\) when \(l_i=0\). Indeed first express \([q-1]_+\) as \(\sup_{0\le l\le1}l(q-1)\), then express the remaining squared positive part by its scalar quadratic dual. The objective in \(g\) is continuous and coercive on the finite carrier span, and at its minimizer an active scalar subgradient gives the displayed dual equality. It follows that the fixed-Gram price is a convex function of the Gram entries, decreasing when the entries are increased coordinatewise. Values of the nonnegative \(t_i\) can be bounded in terms of \(a,\sigma_i,j\) alone, since \(G\) is positive semidefinite; the optimum can be made on a compact set. Hence the price depends continuously on the Gram, including degenerate limits.

If all templates are constant on a common grid of \(L\) intervals, divide their phase choices according to the integer part of \(Lr_i\) and the ordering of the fractional parts. On each such simplex every \(G_{ij}\) is affine in the simultaneous fractional phases: overlap endpoints have fixed order, and each piece contributes a signed length. Thus within a cell the exact alignment is a convex minimization of the displayed dual envelope. A finite set of such convex problems gives the complete phase price. Its minimum need not be at a discrete-cut vertex: Euler's length-five frustrated triple balances three distances in the interior. Pairwise maxima alone cannot encode this feasible Gram cell.


## An exact semidefinite program for each cell

There is a primal formulation, with no need to optimize a separately chosen square root of \(G\) at each phase. On an affine Gram cell introduce \(y\), a nonnegative carrier budget \(c\), and nonnegative \(z_i,d_i\). Minimize \(c+\sum_i d_i\), subject to the phase-cell inequalities and
\[
 \begin{pmatrix}G&y\\ y^\top&2c\end{pmatrix}\succeq0,\qquad
 z_i\ge a-b_i y_i,\qquad z_i^2\le 2\sigma_i^2(1+d_i).
\]
The first block expresses \(y\in\operatorname{im}G\) and \(y^\top G^+y\le2c\), by the generalized Schur complement. The remaining constraints are exactly the epigraph of the clipped residual costs; their squared inequalities can be written as \(2\times2\) positive semidefinite blocks. Thus each phase cell is a single explicit SDP, even when an optimal carrier span collapses. With rational grid, biases, and threshold parameter, the minimum of the finitely many programs is algebraic: the feasible sets are semialgebraic over the rationals and the attainable objective has a finite, attained minimum. An optimal tilt itself can be reconstructed in the actual aligned carrier span by solving \(G\lambda=y\), with \(g=\sum_i\lambda_i f_i^{r_i}\); a nullspace choice of \(\lambda\) does not change \(g\). This makes joint phase selection an exact finite optimization rather than a separate existence statement for the exponent.
