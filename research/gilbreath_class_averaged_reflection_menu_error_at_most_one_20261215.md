# Averaging the reflection menu costs less than one address, at any wheel size

The [fixed-class menu sieve](https://github.com/eliottcassidy2000/math/blob/dd9a440244f21f9ca843a024428b19d28c7ddd65/research/weil_gilbreath_actual_guarded_zero_meetings_primorial_menu_sieve_20261215.md) controls a short half-gap interval without assuming equidistribution of actual prime predecessors. For counting **all** core classes, switch the order of summation. Then the (3^{#	ext{primes}}) inclusion–exclusion error vanishes entirely for the initial gap menu and is replaced by an error of less than one on any shifted interval.

Let M be odd and squarefree, Q=2M, and let I be an interval of B consecutive integers. For a unit core class a mod Q count g∈I with both a−2g and a+2g coprime to M. Denote the average of this count over all unit classes by Avg. Then

    |Avg − B ∏_(ℓ|M)(1−2/ℓ)| < 1,

and for I={1,…,B} the stronger one-sided inequality

    Avg ≤ B ∏_(ℓ|M)(1−2/ℓ)

holds without any additive error and with no relation between B and M.

**Proof.** Fix g and average over a. For a prime ℓ|M, the local survival among unit a is 1 if ℓ|g, and 1−2/(ℓ−1) otherwise (this includes ℓ=3, when survival outside the divisible class is zero). Introduce a random squarefree D|M by independently choosing ℓ with probability 2/(ℓ−1). The product of the local survival fractions is exactly Pr(D|g). Hence the averaged menu is

    Avg = E #{g∈I : D|g}.

For each D the count differs from B/D by less than one, and for the initial interval it is floor(B/D). The expectation E(1/D) factors as ∏(1−2/ℓ). This is a positive convex mixture, not an alternating CRT expansion. In particular the error does not increase when the modulus dwarfs the interval.

The argument handles any number of linear branches a+c_j g. At each ℓ use r_ℓ, the number of distinct nonzero c_j mod ℓ; choose ℓ with probability r_ℓ/(ℓ−1). The average is within one of B∏(1−r_ℓ/ℓ), with the same exact one-sided bound for the initial interval. Shared coefficient classes are counted only once. This gives a finite star-graph/tournament dictionary: rows are common marks a, branches are the proposed reflected offsets; averaging over common marks turns the branch tests into a distribution on divisor gates, not independent random primes.

## Consequence for actual prime panels

Use the same hypotheses and notation as the preceding joint sieve: L=log X, span H, m core primes, maximum outside half-gap B, core wheel Q, the even-left-loss and right-uniqueness regime. Sum over *all* classes a. For each permitted interior-offset choice, before primality there is at most one reflected right offset for each surviving left gap; ignore any extra parity, height, or nearest-neighbor restrictions for the upper count. The menu cardinality summed over classes is at most φ(Q)B∏(1−2/ℓ). The existing upper sieve over primes above the diameter and Q is uniform in a. Thus the bound becomes

    ≪ (X φ(Q)/Q) · binom(floor(H/Q),m−1) · B ∏_(ℓ|M)(1−2/ℓ)
      · [C_(β,A)(m+2) log L log(2H+8B)/L]^(m+2).

This is the full wheel saving for the unconditioned sum over core classes, even when B is shorter than a period or below the scale at which the fixed-class inclusion–exclusion error is useful. It does not improve the fixed-a theorem, imply that actual classes are uniform, or provide a denominator for a conditional zero-meeting frequency. No claim about Gilbreath's anchored wall.

Archive jumps: [the sieve transcript](https://github.com/eliottcassidy2000/abstract-structures/commit/3d5b6c34c2e60ce54e8ec7f6ebaee23d47d100ff) separates the finite menu from the selected prime data, [the translated reflection flag](https://github.com/eliottcassidy2000/translations/commit/b9dbffe7bfec3d44371d8f5489fbf354bc187875) keeps the common reflected address, and [each-problem's prime-gap mismatch](https://github.com/eliottcassidy2000/each-problem/commit/609f33e4272d22ee21724cd585ab5e813f8ae1b1) is a warning against replacing nearest-prime data by a random gap. [Numerology's Artin wheel](https://github.com/eliottcassidy2000/numerology/commit/72636dcc47722591da85e957a2aabce520e11d63) is only a separate provenance link.
