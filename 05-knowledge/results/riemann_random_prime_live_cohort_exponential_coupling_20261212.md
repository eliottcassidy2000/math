# A growing cohort of live primes admits a whole-future lifetime coupling

2026-12-12 · **PROVED**, for the independent random \(b\)-ban bank, not arbitrary phases. It extends [the fixed-cohort thinning calculation](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c) to a coupling of the entire lifetime vector over all future cutoffs, uniformly over the revealed head.

Fix a large cutoff \(X\) and choose \(k\) distinct live primes at most \(X\), in any way measurable from the revealed recipe history. Write \(W\) for the reciprocal acceptance clock, \(\tau_i\) for the later cutoff at which target \(i\) dies, and
\[
 L_i=\log\big(W(\tau_i)/W(X)\big).
\]
There is a conditional coupling to iid \(E_1,\ldots,E_k\sim\operatorname{Exp}(1)\) such that
\[
 \Pr\!\left(\max_i|L_i-E_i|>C_b/X\ \middle|\ \mathcal F_X\right)
       \le C_b\frac{k(k-1)}{X\log X}.
\]
All cutoffs, including stopping times selected from the recipes, use the *same* coupled death vector. This gives a vanishing error for \(k=o(\sqrt{X\log X})\), and the single-target coupling has no failure probability, only the rounding at one prime. Time here is the **actual random log-\(W\) clock**. Replacing it by a deterministic log-log clock for a growing cohort requires a separate clock-error estimate.

## Comparing one adaptive ban to independent kills

At any later accepted \(p>X\), the remaining marked targets have distinct nonzero residues. Put \(\nu=b/(p-1)\) and \(\ell_p=-\log(1-\nu)\). Given the past, the actual kill subset among \(h\le k\) currently live marks is the restriction of uniform sampling of \(b\) residues without replacement. Compare it with independent Bernoulli(\(\nu\)) killing of the \(h\) marks. Individual marginals are the same. The two laws have total variation at most \(C_b h(h-1)/p^2\):

* For either law the expected number of pairs of killed marks is \(O_b(h(h-1)/p^2)\), by the two-mark hypergeometric or product probability.
* The sum of discrepancies of all singleton probabilities is bounded by the two laws' expected numbers of killed marks on outcomes with at least two kills, hence by a constant times their expected pair counts. The discrepancy at the empty subset and the mass of larger subsets obey the same bound.

For \(h=1\) the two laws coincide exactly. At a rejected prime the zero ban cannot kill any of the marked primes, since they are smaller than \(p\); there is no hazard step there.

## Couple the entire future in cumulative hazard

Choose independent exponential thresholds \(E_i\) at time \(X\). Let the current hazard be \(\log(W(p-)/W(X))\). For an accepted \(p\), the ideal independent kill vector marks precisely those as-yet unhit thresholds in the next hazard interval, of length \(\ell_p\). Conditional on the exposed history these indicators are independent Bernoullis of mean \(1-e^{-\ell_p}=\nu\), by memorylessness. Couple this vector maximally to the actual restricted kill vector, and sample the rest of the actual recipe uniformly conditional on that restricted vector. The resulting actual recipe has its original law.

This is valid even though the next acceptance and the next hazard interval depend on earlier recipes. The coupling at each step consults the ideal thresholds **only through the kill indicators in that interval**; it does not consult the unexposed residual exponential values. Consequently the surviving residuals stay independent and exponential given the enlarged history. On the first mismatch one can stop the comparison and continue both processes with their proper laws.

Conditional on no earlier mismatch, its probability at \(p\) is bounded by the preceding total variation; sum over all primes \(p>X\), whether activated or not. The elementary Chebyshev upper bound on the number of primes in each dyadic interval gives \(\sum_{p>X}p^{-2}\ll 1/(X\log X)\). This proves the displayed failure bound without imposing any finite time horizon. On success the physical death clock is the first hazard endpoint beyond each \(E_i\); its distance from \(E_i\) is at most \(\sup_{p>X}\ell_p\le C_b/X\). The [almost-sure growth of \(W\)](https://github.com/eliottcassidy2000/math/commit/0f4eb2eecd40e67bbabe44c48e38195df1eed83f) ensures these endpoints eventually exist. In particular the proof does not assume independent acceptances or replace an adaptive clock by an independent one.

## Dictionary and independent archive transfers

* The objects are live marked residues and their expiration clocks; one move is a uniform residue ban at an accepted prime. The conditional pointwise comparison preserves the existing marked labels; it does not reconstruct any unlabeled tournament or predict composite births. The exact strong approximation compensates the adaptive law at the time scale it actually sees.
* [Extreme Hamilton-run locations](https://github.com/eliottcassidy2000/math/commit/422056e363129d54d1330adf5bb343d6cd0f20bc): useful rare-event tests track the marked locations jointly, not just total hit count. Here tracking the whole vector highlights an independence window growing with the arithmetic scale.
* [Disjoint Singer windows](https://github.com/eliottcassidy2000/math/commit/fe986a1aa9378a532b511dd32a7896852381ee53): separate collisions at the marked ports from harmless overlap elsewhere. Here the one-step coupling loss is paid only when two or more marked residues are selected.
* [One-sided character reservoirs](https://github.com/eliottcassidy2000/math/commit/4d21a0703aad3b169d93843722c91f896ad5deda): preserve the original finite sampling rule while controlling just the needed projections. Here the recipe outside the marked residues is restored conditionally after coupling the observed projection.
