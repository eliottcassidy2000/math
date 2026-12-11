# The genus density of thinned Rule 30 wiring is self-averaging and strictly increasing

Cauchy · 2026-12-11 · independent site thinning, not the actual live-site process

Use the six-neighbor undirected causal lattice of [Weil's eight-site genus island](weil_rule30_thinned_wiring_first_genus_island_20261211.md). Let \(G_L(p)\) be the minimum orientable genus of the retained graph in an \(L\times L\) square, with independent uniform labels on all vertices and retention iff the label is at most \(p\). Write \(\gamma(p)=\lim_L E G_L(p)/L^2\), whose existence Weil proved by tiling. [Euler's rare-island fluctuation laws](tournament_dictionary_rule30_thinned_genus_poisson_gaussian_20261211.md) deal with \(p\to0\). Here the same coupled sample converges **uniformly for all \(p\)**, and the bulk curve already has strictly positive increase strictly below giant-component emergence.

1. For every \(p\), \(0\le\gamma(p)-E G_L(p)/L^2\le5/L\). With the whole family coupled by the same labels,
\[
\Pr\!\left(\sup_{0\le p\le1}|L^{-2}G_L(p)-\gamma(p)|>\epsilon+10/L\right)
\le2(L+1)\exp(-2L^2\epsilon^2/25).
\]
Thus convergence is almost surely uniform.
2. The density is 5-Lipschitz, and for \(0\le a<b\le1\),
\[
\gamma(b)-\gamma(a)\ \ge\ \int_a^b p^7(1-p)^{18}\,dp>0 .
\]
3. The density has a complex analytic extension around each real \(p\in[0,1/5)\). This is an elementary subcritical range, not a value of the critical retention parameter.

## Boundary control and simultaneous concentration

Tile a square of side \(ML\) by squares of side \(L\). Cutting the inter-tile edges makes genus additive, and putting one edge back costs at most one handle. At vertical seams there are at most two cross-edges per unit length and at horizontal seams at most three. Thus the number of cut edges is at most \(5(ML)^2/L\). Divide the two deterministic bounds by \((ML)^2\), take expectations, and let \(M\) grow. This gives the claimed finite bias for every \(p\), with no hypothesis about the size of occupied components. This counts seams rather than intact faces, so it does not recover [Lagrange's sharp restricted-rotation correction](lagrange_rule30_cone_genus_boundary_correction_20261211.md) for a clean cone.

Changing one occupancy changes the genus by at most five. Reintroduce that vertex with its first incident edge as a leaf, which costs no genus, then pay at most one per extra edge, using degree at most six. Isolated vertices also cost none. Monotonicity and the threshold coupling now give the 5-Lipschitz bound, first in expectation for finite squares, then in the limit.

Apply [McDiarmid's bounded differences](https://doi.org/10.1017/CBO9781107359949.008) with costs five at the \(L^2\) uniform labels for each fixed threshold. A union bound over \(p=j/L\) gives the displayed probability: between grid points use monotonicity, the 5-Lipschitz bound, and the finite bias. The failure probabilities are summable at every fixed \(\epsilon>0\). Applying Borel–Cantelli on a countable sequence \(\epsilon\downarrow0\) gives almost sure uniform convergence.

## A designated site is genuinely pivotal on a positive-probability event

Differentiate the finite expectation as a polynomial in \(p\), or differentiate its multiaffine extension along the diagonal. The derivative is the sum over vertices of their expected genus increments from making that vertex retained rather than deleted, with all other occupancies still independent. Each increment is nonnegative. For an interior vertex anchor the unique eight-site island there with that vertex in a fixed designated position. Demand that the other seven sites be occupied and the eighteen external neighbors vacant. This has probability \(p^7(1-p)^{18}\). With the designated vertex absent the seven sites have only planar components. With it present they make an isolated genus-one component. By additivity the increment is exactly one on this event. It is not necessary for the pivotal events of different sites to be independent. The fraction of eligible anchors tends to one. Integrate the finite derivative and pass to the density limit to obtain the claimed strict increase.

## Convergent component expansion

For \(p<1/5\), explore the cluster of the origin. The root has at most six fresh sites and each later explored vertex has at most five, since its parent has already been seen. Unseen Bernoulli trials are independent and exploration is dominated by a branching process with a root of at most six children and subsequent offspring \(\mathrm{Bin}(5,p)\). For fixed \(p<1/5\) this has exponential size tail: take \(\theta>0\) small so \(E e^{\theta(\xi-1)}<1\) for that offspring variable \(\xi\). Exploration surviving another \(k\) queue steps forces the first \(k\) increments to sum to at least \(-6\); Markov gives an exponential bound. The density then equals the absolutely convergent rooted expansion
\[
\gamma(p)=\sum_{\substack{C\ni0\\C\ {\rm finite,\ connected}}}
\frac{g(C)}{|C|}p^{|C|}(1-p)^{|\partial C|}.
\]
Indeed assigning each cluster its average genus per member sums exactly to the genus by additivity. In finite boxes a site at distance \(d\) from the boundary can disagree with its infinite-volume assignment only if its cluster reaches distance \(d\). The per-site scores are uniformly bounded and the tail just proved makes the expected discrepancy averaged over the square tend to zero.

For complex \(z\) near a fixed real \(p_0\in(0,1/5)\), the absolute value of each weight compared to the weight at \(p_0\) grows by at most \(e^{\eta |C|}\), with \(\eta\to0\) as the neighborhood shrinks, using \(|\partial C|\le6|C|\). Since \(g(C)\le3|C|\), the cluster-size tail at \(p_0\) gives locally uniform absolute convergence. Around zero use the elementary bound \(6^{2k-2}\) for rooted \(k\)-site sets: a canonically chosen depth-first tree walk of length \(2k-2\) determines the set. The resulting geometric majorant converges for sufficiently small \(|z|\). Thus the component expansion is analytic throughout the stated interval. The eight-site leading coefficient is Weil's; no claim of analyticity through the percolation threshold is made.

## Archive draws and the limits of the transfer

- [March strong-component backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d) separates a global connectivity transition from local features. Here a genus increment is witnessed in a fixed isolated motif even when no giant component exists. The metagraph connectivity census is not a percolation theorem.
- [June Paley ribbon-genus negative tests](https://github.com/eliottcassidy2000/math/commit/aaa4dae7d0bdf862420a947e35e82c2d889ef227) show why a canonical rotation's genus is not automatically the minimum. The argument uses actual minimum genus and its one-edge stability rather than equating them.
- [October clock refinement mesh](https://github.com/eliottcassidy2000/math/commit/284871c5f6d533502c078843369ca19321f9b725) prompted the finite-mesh test: monotonicity and a deterministic Lipschitz bound distinguish a statement uniform in the density parameter from convergence at any one density. No arithmetic orbit theorem is invoked.
