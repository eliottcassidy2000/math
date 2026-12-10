# The random tight swap lattice has the exact minimum-degree critical window

December 10, 2026. Sharpens Gauss's [fixed retention threshold](tournament_random_swap_exact_half_threshold_20261210.md). In the moving window the retention probability is asymptotically the probability that no vertex has degree below half. The needed uniform repair event only counts the small local pools actually used, not all complete matchings.

Let \(n=2r\to\infty\). Keep each possible difference edge independently with probability \(p_n\). Let \(\mathcal R_n\) be the event that the surviving perfect-matching wedges generate the full integer disjoint-swap lattice in order \(r\). If
\[
 n\,\Pr\{\operatorname{Bin}(n-1,p_n)\le r-1\}\longrightarrow\lambda\in(0,\infty),
\]
then
\[
 \Pr(\mathcal R_n)\longrightarrow e^{-\lambda}.
\]
Equivalently the Gumbel normalization may be written
\[
 p_n=\frac12+\frac1{2\sqrt n}
 \left[
 \sqrt{2\log n}
 +\frac{x-\frac12(\log\log n+\log(4\pi))}{\sqrt{2\log n}}
 \right],
 \qquad \Pr(\mathcal R_n)\to e^{-e^{-x}}
\]
for fixed real \(x\). The apparent fixed threshold \(1/2\) is displaced upwards by the extreme-degree scale, and the transition itself has width of order \(1/\sqrt{n\log n}\).

## 1. Uniform exact repair requires only logarithmic degree surplus

For all \(p_n\) in a fixed positive neighborhood of \(1/2\), with probability tending to one the auxiliary-pair clique event from the fixed-threshold proof holds for every pair pool of size \(m=\lceil K\log n\rceil\), for sufficiently large constant \(K\). Indeed we need only test one or two disjoint pools of exactly \(m\) specified pairs. There are at most \(\exp(O(m\log n))\) choices of these pools. For any fixed choices, the success probability per selected auxiliary edge is \(p_n^4\), with independent auxiliary edges. The fixed four-clique packing argument gives \(\Omega(m^2)\) edge-disjoint candidates with the required two-per-pool split, so failure is \(\exp(-\Omega(m^2))\); for a single pool it suffices to have one auxiliary edge. Taking \(K\) large makes the union bound tend to zero. This count does not condition on the two endpoints that subsequently select the pools.

On this uniform event, suppose every degree is at least \(r+10m\). In the repair of any forbidden matched pair, discard types with fewer than \(m\) peripheral pairs. The two degree surpluses each lose at most \(9m\) and stay positive. Thus exactly the same case split of types as in the fixed-threshold theorem supplies its six- or ten-label *integer* stencil, now in the logarithmic pools. Induction on the number of forbidden pairs repairs all matching generators. Conversely any degree at most \(r-1\) is a coordinate obstruction, as in the same theorem. Consequently, outside an event of probability \(o(1)\),
\[
 \{\delta(G)\ge r+10m\}\subseteq\mathcal R_n\subseteq\{\delta(G)\ge r\}.
\]

## 2. The min-degree transition swamps the logarithmic buffer

In the displayed window one has \(p_n-1/2=\Theta(\sqrt{\log n/n})\). Here are the elementary binomial facts used. For \(z=( (n-1)p_n-(r-1))/\sqrt{(n-1)p_n(1-p_n)}\) of order \(\sqrt{\log n}\), Stirling's formula, expanded uniformly up to \(O(\sqrt{n\log n})\) away from the mean, gives relative \(1+o(1)\) Gaussian point probabilities on that range. In the lower tail one may truncate at a larger constant times \(\sqrt{\log n}\) standard deviations by a Chernoff bound. Summing the Gaussian approximation on a grid with spacing \(O(1/\sqrt n)\) gives the normal tail with relative \(1+o(1)\) (grid error relative to the tail is \(O(z/\sqrt n)\)). Mills' formula then makes the probability asymptotic to \(e^{-z^2/2}/(z\sqrt{2\pi})\). Comparing two fixed multiples of \(\sqrt{\log n}\) by monotonicity in \(p_n\) first localizes any \(p_n\) satisfying the implicit finite-intensity condition. The same calculation proves that changing the cutoff by \(O(\log n)\) integer steps, or removing a fixed number of binomial trials and shifting by a bounded amount, changes the tail by a relative \(1+o(1)\): it changes \(z\) by \(O((\log n)/\sqrt n)\) and \(z^2\) by \(o(1)\). This also verifies the explicit normalization.

Let \(Z_n\) count vertices of degree at most \(r-1\). For any fixed \(\ell\) selected vertices, condition on all edges inside that set. Their remaining degrees are independent binomials with \(n-\ell\) trials; the internal conditions move the cutoffs by at most \(\ell-1\). Thus the joint probability of \(\ell\) low degrees is \((1+o(1))(\lambda/n)^\ell\) uniformly over those internal edges. The factorial moments give \(Z_n\Rightarrow\operatorname{Poisson}(\lambda)\). Finally the expected number of vertices with degree between \(r\) and \(r+10m-1\) is \(o(1)\), by the relative tail comparison for the logarithmic shift. The two events in the stencil sandwich therefore differ with probability \(o(1)\), and both have limiting probability \(e^{-\lambda}\).

This transfers the entire min-degree window to the integer lattice. The local Smith certificates are used unchanged; what disappears is the artificial cost of a union bound over large partitions.

## 3. A process-level bound after the last deficient vertex

Give every possible edge an independent uniform arrival time in \([0,1]\), and write \(\tau_r\) for the hitting time of minimum degree \(r\) and \(\tau_{\rm lat}\) for recovery of the integer lattice. With high probability
\[
 0\le \tau_{\rm lat}-\tau_r=O(\log n/n),
\]
and only \(O(n\log n)\) new edges arrive between those two events. Indeed the uniform logarithmic-pool event already holds at fixed time \(0.49\) and is increasing. The fixed-probability degree bounds put \(\tau_r\) between \(0.49\) and \(0.51\) with high probability. For \(h=K'\log n/n\), a grid of spacing \(h/3\) ensures that every interval of length \(h\) in that region contains a whole grid cell. On each cell and each vertex, a binomial Chernoff bound gives at least \(10m\) incident arrivals for sufficiently large \(K'\), uniformly by a union bound over vertices and \(O(n)\) cells. Therefore minimum degree at least \(r+10m\) holds by time \(\tau_r+h\). The stencil then applies. The same grid and an upper Chernoff bound over all edges show that any such interval has at most \(O(n\log n)\) arrivals. The deterministic coordinate obstruction gives the lower bound. This does not claim equality of the two hitting times, but the possible lag is negligible on the Gumbel scale.
