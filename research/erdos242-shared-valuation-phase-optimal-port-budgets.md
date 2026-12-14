# Exact minimum row budgets for the shared-valuation Erdős–Straus certificate

Retain the 337 prime offsets \(11\le q\le5000,\ q\equiv3\bmod4\) and the [210 shared phases modulo 176,400](https://github.com/eliottcassidy2000/math/commit/a49cb48b444697901268c60ca997edba4c6cd8f9) of primes \(p\equiv1\bmod840\). The first denominator is \(x=(p+q)/4\) and the forced block is \(\gcd(x,210^2)\). Use only the two [fixed, factorization-free residue tests](https://github.com/eliottcassidy2000/math/commit/0e7c399e3e584072d1540685964624fd09a7e5d5), \(-S_F\) and \(-4F S_F\), where \(S_F\) is the set of actual divisor ratios of \(F\) modulo \(q\). Count the union, not the sum. If all 337 rows are used this reproduces 99.9821072605% relative CRT coverage.

The exact minimum numbers of selected rows are as follows. Coverage means the average over the 210 phase products, not the worst single phase. The lower-budget column is a rigorous upper bound for **every** bank with one fewer row, rounded upward.

| Target coverage | Minimum rows | One-fewer upper bound | Attained coverage (approx.) |
|---:|---:|---:|---:|
| 90% | 6 | 87.584674% | 90.436490% |
| 95% | 9 | 94.111692% | 95.250112% |
| 97.5% | 13 | 97.306667% | 97.721930% |
| 99% | 21 | 98.985779% | 99.077497% |
| 99.5% | 30 | 99.498930% | 99.529941% |
| 99.8% | 49 | 99.796805% | 99.803329% |
| 99.9% | 74 | 99.899141% | 99.901378% |
| 99.95% | 112 | 99.949711% | 99.950407% |
| 99.98% | 254 | 99.979980% | 99.980024% |

For instance the first nine exact greedy choices are \(23,11,47,167,59,71,239,19,79\). That nine-bank's worst single phase is about 90.52%, not 95.25%. The full ordered list is an output of the replay. The tangent also proves the displayed attaining selections are the **unique optimal subbanks at their own sizes** for 13, 30, 74, 112 and 254 rows; the other entries certify the minimum budget without asserting uniqueness.

## Why the lower bound does not require exhaustive subsets

With start phase \(s\) fixed, let \(c_{s,q}\) be the number of good nonzero classes modulo \(q\), computed by enumerating ratios of the forced block. Its miss fraction is \(b_{s,q}=1-c_{s,q}/(q-1)\). Since the port primes are distinct and coprime to the phase modulus, CRT gives the exact \(s\)-conditional miss probability as a product. All 210 phases have the same relative weight because their representatives are units and lie in the specified progression. For a selection vector \(z\) define
\[
 f(z)=\frac1{210}\sum_s\exp\!\left(-\sum_q z_q a_{s,q}\right),
 \qquad a_{s,q}=-\log b_{s,q}.
\]
This is convex on the full fractional selection cube. At any chosen trial bank \(A\), put \(g_q=\mathbb E_s[b_s(A)a_{s,q}]\), with \(b_s(A)\) the actual remaining fraction for that same phase. The tangent gives
\[
 f(B)\ge f(A)+\sum_{q\in A}g_q-\sum_{q\in B}g_q .
\]
To lower-bound all \(k\)-row miss fractions, replace the last sum by the \(k\) largest \(g_q\). This comparison is global over the stated 337 rows. If \(A\) itself consists of the strict top \(k\) tangent weights, its strict separation also certifies unique optimality. Greedy only supplies a trial bank and an attaining example; it is not a hypothesis in the lower bound. This differs from [sorting unconditional direct probabilities](https://github.com/eliottcassidy2000/math/commit/32f747aa11c14ce2f8833fb7173e67e3a1aca1eb), where there is no shared phase to reweight.

The [integer replay](https://github.com/eliottcassidy2000/math/blob/b3285da3c5aac753347dd33668e27a637a00f987/04-computation/erdos242_shared_phase_port_budget_certificate.js) selects greedy marginals by exact rational comparison and evaluates exact coverage products. To certify the tangent, bound each logarithm at scale \(10^{15}\) by flooring its first 55 terms, then adding 56 units for an upper bound. Indeed each class fraction is at most \(1/2\) here (the two lists lie in the nonsquares), and the remaining log-series tail times the scale is less than one. All comparisons with target coverages are then integer inequalities, including the strict separations. Complementary port choices outside the tested 337, stronger residue tests, factoring, and actual missed primes are outside the scope.

The transfer is a marked-phase lower bound: a currently hard phase carries more tangent weight, while a phase already nearly covered carries less. It uses the atlas's [coherence-versus-cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md), [marked layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), and [conditional product rather than unconditional independence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/far-prime-joint-wheel-gap-occupancy.md).
