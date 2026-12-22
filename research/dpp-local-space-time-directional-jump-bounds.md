# One DPP trajectory with simultaneous birth and death budgets on space-time

[Hadamard's simultaneous local coupling](https://github.com/eliottcassidy2000/math/blob/9032689b7a756f50e1a3fa340862a50e512f7594/research/hadamard-continuous-dpp-local-weighted-simultaneous-coupling.md) controls local discrepancy for a pair. Here is a directional space-time lift. Work on a locally compact second-countable space with a Radon reference measure as in that coupling result. Let K_t, 0≤t≤1, be locally trace-class positive contractions, and suppose
    K_t−K_0 = ∫_0^t A_u du
for a selfadjoint trace-class Bochner-integrable derivative A. Write μ_{A_u^±}(B)=Tr(χ_B A_u^± χ_B).

There is one jointly defined càdlàg point-process path with all the specified DPP marginals, with finitely many point births and deaths over the full interval almost surely. Its expected counting measures of births and deaths satisfy, simultaneously on all Borel subsets of (0,1]×space,
    E births ≤ du μ_{A_u^+},      E deaths ≤ du μ_{A_u^-}.
For a positive operator derivative the path is increasing and attains the birth budget exactly. In particular no comparison needs to identify points only up to a cell, or choose different couplings for different space-time boxes.

## Interval coupling

For s<t and a compactly supported continuous weight w≥0, the weighted pair inequality and triangle inequality give an attainable expected discrepancy at most
    ||sqrt(W)(K_t−K_s)sqrt(W)||_1
      ≤ ∫_s^t ||sqrt(W) A_u sqrt(W)||_1 du
      ≤ ∫_s^t Tr(W |A_u|)du.
Use simultaneous feasibility as in Hadamard: on the weakly compact coupling class each weighted discrepancy is lower semicontinuous and affine, so separating any infeasible finite vector of bounds would produce a single nonnegative weighted bound in contradiction; then compactness gives a common pair coupling. Since the difference in marginal expected point intensities is exactly ∫_s^t μ_{A_u}, splitting the discrepancy and signed difference by half gives simultaneously the two one-sided bounds on each spatial set. No operator inequality |∫A|≤∫|A| in Löwner order is used or needed.

## Glue in time and keep real jump locations

Glue consecutive interval couplings on each nested finite dyadic grid. Fixed dyadic adjacent-pair marginals of the coarser grids need not have been directly coupled, but sums of their directional discrepancies are bounded by the sum of the corresponding fine directional discrepancies: for any spatial test weight this is the pointwise triangle inequality for positive or negative measure parts. Take a consistent subsequential limit on the countable dyadic time set by tightness of all fixed marginals. Lower semicontinuity of weighted positive/negative parts under vague convergence preserves every coarser-grid budget.

For the constant weight 1 use compact exhaustion. Thus the increasing dyadic variation sums have bounded expected total, hence are finite almost surely. For configurations taking integer values, each nontrivial move has cost at least one. A path on a dense countable time set of finite total variation therefore has one-sided limits and is piecewise constant with finitely many changes. Take the right-continuous version, retaining the prescribed final marginal. There is no jump at any deterministic time almost surely: enclosing it in a shrinking dyadic interval bounds the expected variation there by the integral of ||A_u||_1, which tends to zero. This also ensures endpoint values agree at the grid times. The real-time marginals follow by continuity of the local Laplace functionals under trace-norm perturbations. Summing positive and negative jump measures over nested dyadic partitions recovers actual space-time births and deaths, including simultaneous changes at several locations. The bounds on dyadic intervals and continuous spatial weights then give measure domination on all Borel sets. If A_u≥0, deaths have expectation zero and a.s. do not occur; marginal intensity differences give equality for births.

## Older mechanisms
- [Rule 90 rooted path ownership](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/shannon-rule90-rooted-path-bijection-gilbreath-prime-ownership.md) retains the actual first named site behind a path event.
- [Nim arbitrary temporal probes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/kaczynski_nim_temporal_arbitrary_time_rank_pascal_cut_20261211.md) distinguishes one physical trajectory probed at compatible times from separately optimized time reads.
- [November symmetry-compatible rebirth](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/session248_recursive_symmetry_20261110/birth/PROOF.md) makes the actual marked birthplace rather than the terminal count part of the construction.
