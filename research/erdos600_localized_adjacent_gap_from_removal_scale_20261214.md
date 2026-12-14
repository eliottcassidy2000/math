# Localize an adjacent-cap gap by the removal scale

Use the [fractional cloning recurrence for adjacent caps](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md), where \(a_b(n)=F_b(n)/n^2\) and \(g_b=F_{b+1}-F_b\). One can force a gap in a **specific finite size interval**, given the normalized edge-count drop, without estimating pointwise \(g_b\).

For every fixed b there is \(c_b>0\) with the following property. Let m be large and T≥1. Assume that \(a_b(n)\le a_b(m)/4\) for every integer \(n\in[me^T,2me^T]\). Then some \(n\in(m,2me^T]\) satisfies
$$
\frac{g_b(n)}{n^2}\ge \frac{c_b a_b(m)}{(T+1)^2},
$$
provided \(T\le c_b m\). (The interval restriction in the hypothesis is only where the final point of the construction lies.) This is a localization of the limsup mechanism, not the pointwise conjecture.

Choose a constant cloning fraction \(P=\eta_b/(T+1)\) at each step, rounding the number cloned upward. Stop the first time \(m_j\ge me^T\). If \(\eta_b\) is small and \(T\le c_bm\) with \(c_b\) small enough, the actual fractions lie between P and 2P. There are at most \(2T/P+1=O_b((T+1)^2)\) steps since \(\log(1+P)\ge P/2\). The last \(m_j\) is at most \(2me^T\). The sum of cloning-loss factors \(C_b[(k_j/m_j)^2+(k_j/m_j)/m_j]\) is \(O_b(\eta_b)\) by the displayed step bound and \(1/m_j\le P\). Choose \(\eta_b\) so the product of all factors \(1-\mathrm{loss}_j\) is at least 1/2. Iterating the recurrence gives
$$
a_b(m_j)\ \ge\ \tfrac12 a_b(m)-\sum_{i=1}^{j}\frac{g_b(m_i)}{m_i^2}.
$$
The stated terminal upper bound pays at least \(a_b(m)/4\) into the gap sum. Pigeonhole over the at most \(O_b((T+1)^2)\) steps.

**Why the quadratic scale appears.** In this argument the sum of fractions buys log size and the sum of squared fractions spends edge budget. Cauchy–Schwarz implies that any path buying a log-size increase T under a bounded sum of squares needs Ω(T²) steps. Thus equal small fractions achieve the optimal order for this particular transport argument; improving its T² denominator would require more than just retiming the cloning schedule. The triangle removal lemma ensures eventual density drops, but by itself does not force one in a prescribed short window.
