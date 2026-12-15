# The sign-relaxed mod-3 obstruction has a Poisson depth window

The [exact sign-relaxed residue language](https://github.com/eliottcassidy2000/math/blob/1983fd8853c5158a9ecc869265740b8be06f0f91/research/gilbreath_mod_three_exact_sign_relaxed_residue_language_20261215.md) gives a finite test for a zero run at depth d≥2 on n marked prime residue sites: either the word is constant, or it has no monochromatic run of d+1 sites. For a nonzero constant bottom residue at depth d≥1 the condition is no monochromatic run of d+2 sites. The resulting model has an exact transition on the logarithmic scale of d; this sharpens the older disjoint-block bound by retaining overlap, not by assuming independent fold signs.

Use a symmetric binary Markov residue model with probability ρ∈(0,1) of staying on either unit class, independently of earlier history conditional on the current class. Its stay indicators are i.i.d. Bernoulli(ρ); multiply the transition probabilities to see independence. No assertion is made that consecutive primes obey this model.

Write M=n−d−1 and q=(1−ρ)ρ^d. An internal monochromatic run of d+1 sites has a unique counted start if it is preceded by a switch; the start pattern in the stay tape is 0 followed by d ones. Let C count such starts. Then exactly

    E binom(C,r) = binom(M−d(r−1),r) q^r   (r≥1),

with the binomial interpreted as zero when fewer than r separated starts exist. The count follows by subtracting (j−1)d from the jth ordered start. Starts closer than d+1 are incompatible; farther apart depend on disjoint transition indicators and are independent. This is a one-dimensional spacing count rather than a claim about independence of overlapping folds.

**Sharp logarithmic window.** Suppose n grows with nρ^d staying in a fixed compact subset of (0,∞). Then the probability, for the sign-relaxed model, that the residue word allows a zero run is

    exp(−n(1−ρ)ρ^d)+o(1).
    
For a nonzero bottom the corresponding formula has ρ^(d+1) instead. In particular at ρ=1/2 the zero-run hazard is n·2^(−d−1), including the factor one half from start-of-clump counting. Treating all length-(d+1) windows independently would miss it.

Proof: in this window d=O(log n), so each fixed factorial moment differs by o(1) from the corresponding Poisson factorial moment with mean n q. Use Bonferroni at fixed even/odd truncation lengths and then send the truncation to infinity; the estimates are uniform on compact mean ranges. The initial monochromatic run is missed only with probability ρ^d=o(1). The constant-word exception contributes ρ^(n−1)=o(1). The same formulas give convergence to one if nρ^d→0 by a union bound; if nρ^d→∞, C has Var C≤E C because overlapping indicators are mutually exclusive and nonoverlapping indicators independent, so the probability tends to zero. This is an exact allowance probability in the positive-integer sign-relaxed residue model, and only an upper bound for a fixed-choice fold, even under the assumed residue law.

The [ternary run language](https://github.com/eliottcassidy2000/math/commit/1983fd8853c5158a9ecc869265740b8be06f0f91) and [two-sided first-return gates](https://github.com/eliottcassidy2000/math/blob/91ae3e61d728b1ee36552202ff9f441cb108f324/research/gilbreath_uniform_chamber_first_return_rank_defect_all_depths_20261215.md) both avoid multiple charging inside one clump, but this law uses just the initial residue word. For real primes, the [short-prime-string theorem](https://github.com/eliottcassidy2000/math/blob/fbed1b65a566e184ef1840ac1a6ac7c3513e77ee/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md) gives the separate unconditional location-dependent bound and not this distribution or a proof from the prime 2.
