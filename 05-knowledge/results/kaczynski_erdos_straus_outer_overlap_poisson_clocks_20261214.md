# Outer overlap clocks: marked Poisson extremes beyond the Gaussian bands

[Euler's two spatial clocks](https://github.com/eliottcassidy2000/abstract-structures/commit/dd53e31e5f3c45b670a0709afdeb7deae6b0bc60) distinguish the buildup of single-label Gaussian noise on a logarithmic scale from overlap noise at residuals of order \(T\). There are two further, much sparser clocks: the *last* pair-overlap rows occur at order \(T^2\), while the *last* triple-overlap rows occur at order \(T^{3/2}\). This is different from [the interior single-label Poisson spacing law](https://github.com/eliottcassidy2000/math/commit/8c681a9fe1c49b3769eaa779fa1e78d8dc18a415), which zooms around a threshold on the macroscopic log-residual axis.

## Statement

Keep the same full single-auxiliary-prime window: a uniform prime \(p\in[X,2X]\), \(p\equiv1\bmod4\), residuals \(1<m\le M=(\log X)^A,\ m\equiv3\bmod4\), auxiliary interval \((Y,Z]\) of log–log width \(T\), and labels with congruence targets \(-1,-p,-p^{-1}\). Write \(V_m=m/\phi(m)\) and let \(V\) be the odd-prime totient-ratio Euler product of the [earlier Gaussian laws](https://github.com/eliottcassidy2000/math/commit/b3c6a0ff61372b47ca814e1b7c512d64a77c6657). For a fixed subset \(S\) of \(k=2\) or \(3\) labels, place a point at \(m/T^{k/(k-1)}\) whenever that row carries every label of \(S\), regardless of additional labels.

The resulting four processes (three pairs and the triple) converge jointly on \((0,\infty)\) to **independent Poisson point processes**. For each process of order \(k\) its location intensity is
\[
\frac14 \mathbb E V^k\,z^{-k}\,dz.
\]
The limiting row mark \(V_m\) has the \(V^k\)-weighted law of \(V\). For each occupied label at these rows there is, with probability tending to one on any compact positive location interval, a unique witness; its log–log position \((\log\log q-\log\log Y)/T\) is an independent uniform mark on \([0,1]\), also independent of the row mark. Equivalently the joint intensity for these coordinates is \(z^{-k}dz\,v^k\Pr(V\in dv)\prod_{i\in S}db_i/4\).

In particular, if \(H_S\) is the largest overlapping residual, or zero if there is none, then for any \(z>0\)
\[
\Pr\bigl(H_S/T^{k/(k-1)}\le z\bigr)
\longrightarrow
\exp\!\left(-\frac{\mathbb EV^k}{4(k-1)z^{k-1}}\right).
\]
All four extreme locations are independent in the limit, and independent jointly of the fixed-time Gaussian values of the seven spatial modes (in particular the [two-scale endpoint fluctuations](https://github.com/eliottcassidy2000/math/commit/b3c6a0ff61372b47ca814e1b7c512d64a77c6657)). These are statements about marked certificate rows, not extreme denominators among all Erdős–Straus representations.

## Rare events at a scaled location

Let \(U=T^{k/(k-1)}\), and first restrict to \(aU\le m\le bU\) for fixed \(0<a<b\). For any event requiring at least one hit at a row where targets coincide, the total expectation is \(O(T\sum_{m>aU}2^{\omega(m)}/\phi(m)^2)+o(1)=o(1)\), by the same two-factor CRT and residue estimate used in the two-scale theorem. Replace targets by distinct reduced classes on those rows as there; this is now harmless even for a count of order one. The probability of a \(k\)-label row with an extra witness for one of its \(k\) labels is also negligible. Indeed distinct labels now require distinct primes, and the fixed \((k+1)\)-factor bound sums to \(O(T^{k+1}\sum_{m>aU}\phi(m)^{-k-1})+o(1)=O(T^{k+1}U^{-k})+o(1)=o(1)\). The elementary tail \(\sum_{m>H}\phi(m)^{-r}\ll_r H^{1-r}\) for fixed \(r>1\) follows from \(\sum_{m\le x}(m/\phi(m))^r=O_r(x)\) by the positive squarefree-divisor expansion and dyadic summation.

For chosen mark bins \(B_i\subset[0,1]\) of interval lengths \(|B_i|\), the independent categorical model and uniform Siegel–Walfisz give the per-label intensity \(|B_i|T/\phi(m)\) up to arbitrary log-power error. Fixed factorial moments, or fixed labeled-absence moments with the chosen bins, transfer exactly as in the [critical-pattern process](https://github.com/eliottcassidy2000/math/commit/b05e16357de048aa1365df3f311c28f35604654d). The proof there does not depend on the bins: each auxiliary prime contributes the forbidden roots for its own bin only. In particular for fixed sets of named rows the row-pattern probabilities agree to arbitrarily high reciprocal-log accuracy with the product probabilities from independent Poisson label/bin occupancies. This is enough even after summing any fixed number of row positions across the polylogarithmic window.

Hence the leading probability of the specified event at a given row is \((T/\phi(m))^k\prod_i |B_i|\). Errors from an extra witness were just bounded, and the maximum event probability on \([aU,bU]\) tends to zero by the usual subpower totient bound. Arithmetic averaging gives
\[
\sum_{\substack{aU\le m\le bU\\m\equiv3\ (4)}} (T/\phi(m))^k\,f(m/U,V_m)
\longrightarrow\frac14\int_a^b z^{-k}\,\mathbb E[V^k f(z,V)]\,dz
\]
for bounded continuous \(f\). For finitely many odd primes this is CRT and Riemann summation; the positive divisor expansion and the bounded average of \((m/\phi(m))^{k+1}\) give uniform integrability as the other primes are restored. The scaling is exact since \(T^k U^{1-k}=1\).

For different pair colors on the same compact location range, a row carrying both colors must carry all three labels. Its expected count on the pair scale is \(O(T^3(T^2)^{-2})+o(1)=o(1)\). Thus the three limiting pair processes are independent by joint factorial moments across disjoint rows. Positive compact location ranges for pairs and triples use disjoint actual rows for large \(X\), giving the remaining independence. The same factorial-moment argument with bins proves the stated joint marking law.

## Extremes and separation from the Gaussian modes

Beyond \(DU\), the expectation of the number of \(k\)-label rows is \(O(D^{1-k})+o(1)\) by the \(\phi^{-k}\) tail and the affected-hit estimate. This gives the required control at infinity for the maximum; on compact scaled intervals the void probability is that of the limiting Poisson process. Integrating \(z^{-k}\) to infinity gives the explicit extreme-value laws.

To check independence from the Gaussian quantities, delete the finitely many compact extreme-location blocks used by any prescribed finite set of Poisson tests before forming the Gaussian sums. In the independent row array, the sum of single-label variances over such a block is \(O(T)\), negligible on squared scale \(T\log M\). For any pair or triple mode the variance removed is \(O(T^2/U)=o(T)\). Centered removed blocks therefore vanish in probability on their respective scales; the same is true for a stopped sum, by the same bound. The row-based transfer of fixed mixed moments applies simultaneously to the retained Gaussian sums and the finite Poisson test counts (each fixed order still uses a bounded number of named rows), and the ideal independent array factors across the disjoint blocks. This proves joint independence and the claim for extremes by the tail bound. In particular a Gaussian overlap fluctuation at residuals \(m\asymp T\) conveys no limiting information about which much later row is the last overlap.

**Archive draws.** [The largest Hermite defect](https://github.com/eliottcassidy2000/math/commit/fd9dc2f479a7bd1eea4e1f16d282dab568036d74) shows how the extreme statistic has a different read from a summed defect. [Split Paley Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/eafd2183d627dd1c320074534e1222d2be02351e) keep residue marks even when aggregate totals agree. [The pair-of-pants mass cusp](https://github.com/eliottcassidy2000/math/commit/1d9c55470648ce68c7c30c086b256dc60d885bf0) is another example of separate local and tail scales, not an implication for the prime count.
