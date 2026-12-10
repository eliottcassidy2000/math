# Shared record rail, different quotient extrema

December 10, 2026. The [tetrahedral–octahedral product record](https://github.com/eliottcassidy2000/math/commit/e676d335402d8ee955a14b81093e6ce3d2b6d2e9) and [elliptic comparison of separate record constants](https://github.com/eliottcassidy2000/math/commit/49c7440e4296b5ba5b8bf764a279db4bdd507e42) prompt a different question: does maximizing both factors at zero also maximize their ratio? It does not, already at p=13. The shared first-order term does give a uniform, convergent quotient law.

Use the even-centered tetrahedral and octahedral four-slot local coefficients, and initially include only p≥5. Write A_p(N), B_p(N) for the factors and R_p=A_p/B_p. Euler's common rail estimate gives R_p(N)=1+O(p^−3/2) uniformly in p-adic N, because the 2/p bonus for p|N cancels. The products converge uniformly in the profinite odd-prime target. All factors are positive and continuous, so the quotient has compact support bounded away from zero. By CRT and the uniform tail bound its exact limsup and liminf through ordinary positive integers are

    R_+ = ∏_(p≥5) max_(u∈Z_p) R_p(u),
    R_- = ∏_(p≥5) min_(u∈Z_p) R_p(u).

For example, to approach R_+, optimize the first finite bank inside sufficiently small open congruence neighborhoods. These neighborhoods cut out one progression of positive density, and the remaining quotient has deterministic log error O(Y^−1/2) beyond cutoff Y. The infimum is identical with minima. The formula also describes the limiting law as the independent product of R_p(U_p) with the same Haar draw U_p in the two slots at each p. One cannot use independent draws for the two factors. Fixed small factors at 2 and 3 can be restored, or conditioned on, separately.

At the common central target, the individual record maxima are A_p(0), B_p(0), but the central product ratio ∏ A_p(0)/B_p(0) lies strictly between R_- and R_+. The following exact finite witnesses use g_λ(x)=x³−λx. Tetrahedra use λ=1 with target 6N; octahedra use λ=−1/2 with target (3/2)N. Finite counts below are fourth cyclic convolutions of their single-value histograms. The indicated noncentral targets have no fully critical vector in either case, so dividing by p³ gives the exact local densities without a higher-digit term.

| p | N mod p | tetrahedral count | octahedral count | ratio | central ratio |
|---|---:|---:|---:|---:|---:|
| 7 | 1 | 336 | 357 | 16/17 | 1 |
| 13 | 4 | 2275 | 2067 | 2275/2067 | 2509/2457 |

The central entries use [the exact zero-rail trace](pollock_four_zero_rail_elliptic_cauchy_20261210.md) and its quadratic-twist extension, including critical lifts. At p=7 and p=13 the inequalities are strict. Thus independently optimizing the ratio primes is a different problem from comparing the two Euler record constants. Use the finite depth alternatives on critical rails if numerical quotient endpoints are needed.

Finally the saved-shift approximation to the real-factor-normalized smooth counts makes the corresponding ratio differ by o(1) from the full local ratio off a polynomially sparse exception set: each local product is uniformly bounded below, each is O((log log X)²), and the normalized count errors are power-saving. Every finite optimizing progression has positive density, so its values survive deletion of the analytic exceptions. This transfers the endpoint limits to ratios along the good targets; it does not assert bounds on the actual count ratio at bad targets (where it could even be undefined).
