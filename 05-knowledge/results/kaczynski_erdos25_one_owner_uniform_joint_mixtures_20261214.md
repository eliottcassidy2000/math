# One-sided overlap ownership controls the whole Erdős #25 profile

[Gauss's one-owner second moment](https://github.com/eliottcassidy2000/math/commit/d543a740d6ebda8dda860c3f10898354cb7fdfb8) requires paid gcd marks at just one end of each compatible pair and proves scalar logarithmic density. [The bounded-incident theorem's uniform upgrade](https://github.com/eliottcassidy2000/math/commit/06060d91a91cb24061d4239540cf8e3b974d4129) uses colored rows to preserve joint witness thresholds. The same upgrade works in the strictly broader one-owner setting, and the one-owner constant gives a linear Haar charge for countable mixtures.

Each row of a component has a finite delay at least its own modulus and nonnegative weights on its divisors, summing to at most B. Each compatible pair's weights at its gcd sum to at least one. Moduli are distinct across the whole board. The center z is allowed to vary in the profinite integers, translating every residue by z while keeping the delays fixed. Write q_j for the Haar hit mass of component j.

**Conclusion.** For a single component, all fixed witness thresholds in all fixed co-moving residue charts converge uniformly in z to their Haar values in logarithmic density. The same holds in natural density when the set of moduli has counting function o(X). For countably many components the same statements hold, allowing unbounded B_j, if

    Σ_j (1+2B_j) q_j < ∞,

and for natural density assume global sparsity of the modulus set. In particular the joint moving-center cluster set is a singleton under these hypotheses. Unrestricted Erdős #25 remains open.

## Uniform single-hit and tail charge

A common profinite shift preserves pair compatibility, each gcd, and every ownership allotment. The finite-prefix quotient and transfer of weights by a maximum are therefore valid uniformly in z. Fix an original prefix with period P. Outside its accepted classes, Gauss's conditional second moment bounds the tail's logarithmic mass on each class by (1+2B)(1+P/H_X) times its conditional Haar hit mass, times the class's Haar weight. The bound is independent of residue translations, and the sum of the Haar tails outside the prefix is the same for every z (both the prefix and the full board translate together). For fixed P the finite activated prefix converges uniformly by periodicity and its last delay. Let the prefix increase to get uniform scalar convergence; there is also a uniform approximation from below by finite prefixes in upper density error.

For a standalone component taking P=1, the same ledger already gives a bound at every cutoff:

    normalized activated harmonic mass ≤ (1+2B)(1+1/H_X) q.

For natural averages, discard all rows of modulus m>X/ρ_X globally, with ρ_X→∞ slowly and ρ_X #{m≤X}/X→0. Since no row fires before its modulus, the discarded rows together cost o(1) uniformly in z. The natural second moment on the shortened board gives (1+2B)(1+1/ρ_X) q for the remaining part at P=1. For uniform single-component convergence with a fixed prefix use 1+P/ρ_X instead. Thus the tails of the asserted summable component mixture are uniformly negligible; finite component collections combine by their finite-prefix approximations, regardless of intersections. Every subfamily inherits the condition, with no larger ownership weights or component charges.

## Upgrade multiplicity without moving a delay

Independently color the original rows in r colors. The distribution of which colors hit, and its intersection with a fixed co-moving clopen chart, converges uniformly for each fixed coloring: apply the preceding scalar finite-prefix approximation to each of the finitely many color subfamilies, and transfer their joint Boolean tests by periodicity. Averaging over random colors is valid by bounded convergence of the uniform errors.

At a slot of multiplicity at least k, the first k witnesses have distinct colors except with probability at most binom(k,2)/r. Thus the expected “at least k colors” bit approximates the true threshold bit with that uniform error, both for actual witnesses at their original delays and for Haar witnesses (even if infinitely many). Take r→∞ after the averaging limit. Every fixed threshold and chart converges uniformly; finite collections are simultaneous by a union bound and the countable profile follows in its product metric.

This sharpens a scalar one-sided criterion into a joint convergence theorem. It does not assert that every integer board admits an orientation, and the global sparsity in the natural-density mixture is not replaced by sparsity of each component separately.
