# Conjectures.io overnight session, November 29, 2026

**Follow-up:** [Exact failure density and the sharper square-phase bound](../erdos11_exact_density_square_phase_refinement_20261129/README.md) improve the bound below to \(10^{-816}\) and credit Sun–Zhao for the unconditional finite-cover equivalence. The original overnight estimates and argument are retained below.

Ten catalog problems touched, including one extension to an existing counterexample method. These are partial mathematical results, restricted-model theorems, and computational certificates. No full open problem is claimed closed; nothing was submitted or formalized in Lean.

| Target | Result and proof notes |
|---|---|
| Erdős 9 | [Two exponent sheets](../conjectures_io_squarefree_density_exponent_sheets_20261129/README.md): the classical six-prime CRT bank and a ten-prime enlargement cannot cover both sheets, independent of anchor choices. |
| Erdős 11 | [Limiting law and rare-event bound](../conjectures_io_squarefree_density_exponent_sheets_20261129/README.md), improved below: upper density of exceptions among odds below \(10^{-344}\). |
| Erdős 23 | [Defective pentagon](../conjectures_io_defective_pentagon_absorption_20261129/README.md): the sharp \(N^2/25\) cut guarantee persists under a quantitative local or global missing-edge budget and arbitrary allowed satellite contacts, beyond pentagon-homomorphic graphs. [Complete-core proof and five-cut lemma](../conjectures_io_rational_charts_pentagon_cuts_20261129/README.md). |
| Erdős 25 | [Rational affine charts](../conjectures_io_rational_charts_pentagon_cuts_20261129/README.md): logarithmic density for finitely many rational congruence charts, including divergent reciprocal sums and noncoprime moduli. |
| Erdős 44 | [Sidon anchors](../conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md): exact finite-field deletion model and an integer prefix extension at asymptotic ratio \(1/\sqrt 2\). |
| Erdős 50 | [Lacunary kernels](../conjectures_io_totient_lacunary_kernels_20261129/README.md): explicit Liouville points with right increments larger than any fixed power of the step along subsequences. |
| Erdős 51 | [Odd least lifts](../conjectures_io_totient_inverse_low_valuation_20261129/README.md): the least preimage of any totient \(a\) with \(v_2(a)\le4\) is odd, without bounding the odd exponents. |
| Erdős 60, companion | [Clone thresholds](../conjectures_io_clone_splits_clique_witnesses_20261129/README.md): exact first \(C_4\)-cost band for arbitrary clone number at independent neighborhoods in polarity-style constructions. Not the original counterexample. |
| Erdős 151 | [Clique witnesses](../conjectures_io_clone_splits_clique_witnesses_20261129/README.md): a low-overlap condition guarantees a triangle-free edge set hitting all nontrivial maximal cliques. |
| Erdős 1192 | [Moment-curve obstruction](../conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md): a vertical-translate finite-field model needs an extra logarithmic-squared energy factor for full coverage. No implication for arbitrary integer bases. |

## Final refinement to Erdős 11

Use the previous proof's CRT limiting variable \(Z\), active weights \(Y_p\), and threshold \(h=0.624-\delta\). Its distinct-prime bound works unchanged with any upper bound \(\mu\) for the total mean of the high Wieferich weights:
\[
\Pr(Z\le\delta)\le
\mu^\ell\big/\prod_{j=0}^{\ell-1}(h-jM).
\]
Previously \(\mu=1/P\). A fixed prime wheel improves this without assumptions about the larger Wieferich primes. Let \(W\) be the product of small primes, all at most \(P\). For each reduced residue modulo \(W\) its consecutive representatives above \(P\) are at least \(P+kW\) for \(k\ge0\). Monotone integration gives
\[
\mu\le\sum_{p>P}p^{-2}\le \varphi(W)\left(P^{-2}+\frac{1}{WP}\right).
\]
For \(P=4\cdot10^{12}\) use the primes up to 29, \(W=6469693230\); for \(P=10^6\) use the primes up to 13, \(W=30030\). With the same finite Wieferich data and reciprocal-order bound as in the earlier note, exact integer replay gives:
  
| Numerical input cutoff | No representations | Fewer than \(0.01\log_2 n\) representations |
|---|---:|---:|
| \(4\cdot10^{12}\), published finite computation | \(<10^{-344}\) | \(<10^{-332}\) |
| \(10^6\), short finite replay | \(<10^{-79}\) | \(<10^{-78}\) |

Both rows use [Granville–Soundararajan's](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) reciprocal-order bound; no RH or conjectural input. The bound still uses products of 27 distinct large-prime contacts at the zero threshold. These are upper natural densities **among odd integers**, not a no-exceptions result. Run the original replay for the short cutoff and the replay here for the final rational inequalities.

### A conditional route to zero density via finite covers

A finite exponent cover here means a collection of congruences, at most one per distinct odd prime \(p\), of the form \(e\equiv a_p\bmod\operatorname{ord}_{p^2}(2)\), covering all exponents. If one exists, the CRT assignment \(n\equiv 2^{a_p}\pmod{p^2}\) gives a positive-density progression of odd failures.

Conversely, suppose the reciprocal sum of base-2 Wieferich primes converges. In the CRT model only finitely many such primes are active almost surely, since each activation has probability \(d_p/p^2\le1/p\). Also \(\sum_{p\text{ active, non-Wieferich}}1/p<\infty\) almost surely, since its expectation is \(\sum d_p/p^3\le\sum 1/p^2\). For each realization take a cutoff beyond its last active Wieferich prime. If no finite cover exists, the positive surviving fraction at that cutoff cannot tend to zero: when processing a later active non-Wieferich \(p\) in increasing prime order, \(p\) divides \(d_p=p\operatorname{ord}_p(2)\) but none of the earlier moduli. A uniformly chosen surviving old residue lifts uniformly in its new \(p\)-coordinate, so it loses at most a fraction \(1/p\). The surviving proportion is bounded below by the finite-cutoff proportion times a strictly positive infinite product of \(1-1/p\). Thus \(Z>0\) almost surely, so the old limit-law proof gives zero upper density. Under the reciprocal-prime convergence hypothesis, positive exceptional density is therefore equivalent to the existence of a finite exponent cover. The convergence hypothesis and global finite-cover exclusion are not established here.
