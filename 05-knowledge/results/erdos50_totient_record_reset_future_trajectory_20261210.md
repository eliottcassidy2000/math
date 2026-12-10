# Totient extremes reset the radical height, with an independent future trajectory

2026-12-10. Extends the [tilted marked record process](erdos50_tilted_totient_marked_extreme_process_20261210.md). The record no longer just carries the old radical; its immediate and subsequent effects have an exact limiting law.

Under fixed odds tilt \(\theta>0\), use \(p_i,Q_i,R_i,U_i,D_i\) from the canonical-prefix construction. Write \(D_i^*\) for the stationary coupled height and \(V_i=e^{E_i/\theta}/D_i^*\), with iid unit exponentials \(E_i\). For every fixed \(\ell\ge1\), the point process of record candidates, augmented with the next \(\ell\) waiting times \(E_{i+1},\ldots,E_{i+\ell}\), has limit intensity
\[
 dt\,\theta y^{-1-\theta}dy\,
 d^{-\theta}\pi_\theta(dd)\,
 \prod_{j=1}^{\ell}\bigl(e^{-e_j}de_j\bigr)
\]
in coordinates \((i/N,\ U_i/N^{1/\theta},\ D_i,\ E_{i+1},\ldots,E_{i+\ell})\), locally away from \(y=0\). The waits here can equivalently be read from the actual next-prime address differences \(\theta(\log\log p_{j+1}-\log\log p_j)\), by the same hazard coupling.

At a limiting extreme of size \(y\), the next height deviation satisfies
\[
 N^{1/\theta}(D_{i+1}-1)\ \longrightarrow\ 1/y
\]
as an additional point-process mark. At ordinary scale the subsequent heights start from 1 and evolve by \(H_1=1,\ H_{j+1}=1+e^{-e_j/\theta}H_j\), with independent future exponentials. This future trajectory is independent of the record's time, size, and inverse-height-biased past mark. Given the same waits, its difference from a stationary chain contracts at average rate \((\theta/(1+\theta))^j\).

## Proof of the look-ahead marks

The predictable-factor proof of the unmarked process does not directly cover a test that reads future waits. Instead truncate the stationary height to
\[
 D_i^{(L)}=1+\sum_{j=i-L}^{i-1}
   \exp[-(E_j+\cdots+E_{i-1})/\theta].
\]
For fixed \(L,\ell\) each candidate test is a function only of \(E_{i-L},\ldots,E_{i+\ell}\), and different indices more than \(L+\ell\) apart are independent. Conditioned on the truncated height, \(e^{E_i/\theta}/(N^{1/\theta}D_i^{(L)})\) has the stated Pareto intensity exactly above any compactly supported positive threshold for sufficiently large \(N\). The future exponentials are already independent of that pair at any individual index.

For a nonnegative continuous compact test \(f\) supported on \(y\ge a>0\), write \(Z_i=1-e^{-f_i}\). Expand \(\mathbb E\prod_i(1-Z_i)\) by inclusion–exclusion. For every tuple of \(r\) distinct indices, \(Z_i\ne0\) requires \(E_i\ge\log N+\theta\log a\), since \(D_i^{(L)}\ge1\). Distinct \(E_i\)'s are independent, so the expectation of the tuple product is at most \((a^{-\theta}/N)^r\), including overlapping memory blocks. For fixed \(r\), only \(O_{r,L,\ell}(N^{r-1})\) tuples have overlapping blocks. The others factor, and their normalized Riemann sum gives powers of the one-index integral. The inclusion–exclusion series is uniformly dominated by the exponential series, proving the Poisson result for fixed \(L\).

Now let \(L\to\infty\). The positive tail of the perpetuity satisfies \(\mathbb E(D_i^*-D_i^{(L)})\ll_\theta(\theta/(1+\theta))^L\). For a bounded Lipschitz test supported away from \(y=0\), on a history with height error at most \(\varepsilon\), the size mark changes relatively by \(O(\varepsilon)\) and the height by at most \(\varepsilon\). If either test is nonzero the conditional chance is \(O(1/N)\) by the same Pareto threshold. For bad histories bound the change by twice the supremum times \(O(1/N)\); the bad-history event depends only on the past and is independent of \(E_i\). Summed error is \(O_f(\varepsilon+\mathbb E(D_i^*-D_i^{(L)})/\varepsilon)\), tending to zero. Approximation extends the result to continuous compact tests. The already-proved almost-sure relative approximation of actual prefixes and the vanishing hazard errors transfer it to the totient addresses.

## Reset identities

In the stationary model, \(D_{i+1}^*-1=D_i^*e^{-E_i/\theta}=1/V_i\) exactly. In the actual prefix,
\[
 (D_{i+1}-1)U_i=\frac{\log(1/R_i)}{\log p_{i+1}}\longrightarrow1,
\]
by the prime tail comparison. This proves the scaled reset mark, uniformly after discarding finitely many early indices on compact ranges of record sizes. Then finite iteration of the recurrence gives the remaining trajectory marks. The mean contraction against an independent stationary starting height follows from the product of \(\mathbb E e^{-E/\theta}=\theta/(1+\theta)\) at each step. These statements concern typical canonical records, not exceptional derivatives in #50.
