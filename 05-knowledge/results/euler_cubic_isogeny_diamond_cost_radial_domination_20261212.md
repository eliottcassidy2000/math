# At cubic bridge length, typical diamond edits are radial

[Shannon's fixed-radius metric law](https://github.com/eliottcassidy2000/math/commit/65ecc87eefe6b08fe1d2bafaac56a615a9b61728) obtains a Brownian bridge area for edit distance. The radius and length limits do **not** commute. In a widening split tube of radius e, take two independent uniform marked paths of the same admissible length m between fixed core stations, with \(m/e^3\to 2\tau\in(0,\infty)\). If \(D_m\) is the minimum number of diamond edits between them, then
\[
\boxed{\quad D_m/(me)\longrightarrow 1/2\quad}
\]
in probability and in mean. So at the cubic return crossover the edit cost is order \(e^4\), not order \(e^3\) from substituting the vanishing fixed-radius diffusivity into the Brownian-area formula. It is the radial depth in each long branch excursion that supplies the leading term.

## Radial height averages to one-half

Write \(r_t\) for a path's depth divided by e. As in the [radial spectral decomposition](https://github.com/eliottcassidy2000/math/commit/61e8c5632542cadc25aaaec49eba05fc73dee377), Fourier over the core stations gives radial fibers with root diagonal \(x=2\cos\theta\), off-diagonal \(\sqrt{\ell-1}\) at the root, and \(\sqrt\ell\) beyond it. The root-to-root bridge with a specified displacement is the Fourier integral of the corresponding matrix product, with the displacement multiplier. To insert an observation of \(r_t\), put the diagonal matrix \(M_e(j,j)=j/e\) between the two matrix powers. Two observations use two insertions.

Here are the relevant projector estimates, all uniform in x on its compact interval. The positive leading radial eigenvector has coordinate 0 of order \(e^{-3/2}\); on depths \(1\le j\le e\) its normalized coordinates are
\[
u_x(j)=\sqrt{2/e}\sin(\pi j/e)+o(e^{-1/2})
\]
uniformly in j, by the explicit sine eigenvector formula and edge-angle expansion. The negative leading eigenvector is the alternating-sign conjugate of the positive one at \(-x\). Consequently a diagonal insertion transfers a positive leading mode to itself (or negative to itself) with coefficient \(\int_0^1 2y\sin^2(\pi y)\,dy=1/2+o(1)\). The cross-mode coefficient is \(o(1)\) by the alternating version of the same Riemann sum. For macroscopic time segments bounded away from zero every other band is exponentially suppressed by the \(e^{-2}\) gap, since each segment has order \(e^3\) steps.

It follows that one insertion multiplies the limiting bridge amplitude by 1/2 and two well-separated insertions by 1/4. The original scaled amplitude is bounded away from zero at fixed \(\tau,d\) (for example by the positive zero-preterminal contribution in the [conditioned bridge law](euler_cubic_radius_bridge_mixed_endpoint_law_20261212.md)). Thus for times in the interior bounded away from each other and the endpoints, \(\mathbb E r_t\to1/2\) and \(\mathbb E(r_t r_s)\to1/4\) uniformly. The omitted near-diagonal and endpoint regions have vanishing proportions, and \(0\le r_t\le1\). Summing gives the normalized time average \((1/m)\sum_t r_t\to1/2\) in \(L^2\) for each path.

## Longitudinal and ancestor corrections are negligible

In these cubic bridges the total number of core steps has a uniformly bounded exponential moment (with constants depending on \(\ell,\tau,d\)). To see it, multiply the two core step weights by \(e^\eta\) for sufficiently small fixed \(\eta>0\). This replaces the root diagonal by \(2e^\eta\cos\theta\). The same radial edge proof applies on this slightly larger interval, because \(2e^\eta<(\ell+1)/\sqrt\ell\), so the boundary phase denominator stays positive. The bulk normalization remains identical; removing the Fourier displacement factor in absolute value bounds the weighted bridge count by a constant times the unweighted one. Thus the time-averaged axial separation of two paths is \(O(1)\) in mean at this scale.

If the two stations differ, the tree distance is the sum of the depths and the station separation. If the stations coincide, subtract twice the depth of their lowest common ancestor instead. Conditional on station and depth, the two independent paths are uniform on the corresponding side-branch level by the rooted automorphisms. Their probability of sharing the first h branch edges is at most \(\ell^{-(h-1)}\), so the common depth has bounded expectation, uniformly in e and time. Together these two corrections are \(O(m)\) in mean and vanish when divided by me. The exact diamond metric is half the sum of synchronous distances, so the two radial averages give the claimed \(1/2\). The normalized errors also vanish in \(L^1\), which supplies convergence of the mean.

This result is at fixed positive cubic time, with fixed marked core endpoints. It does not identify the later scaling window in which axial Brownian displacement might eventually overtake the radial edit contribution.
