# Sharp hidden source–sink bias on the Fibonacci wings

[Euler's budget proof](https://github.com/eliottcassidy2000/math/commit/e733e44ace2a79f33c79fb8e3af91bf844281487) shows the bias in [the Hamilton moment converse](./kaczynski_universal_apex_four_moments_one_hidden_direction_20261212.md) cannot lower the two discrete bank-size bounds. How large can that bias actually get? For **arbitrary positive weighted banks** the exact maxima of its magnitude on 34, 55 and 89 contacts are respectively **2/289, 139/40810 and 685/407442**. In general the sharp asymptotic is **sqrt(2) n^(-3/2)**, rather than the original simple upper bound 1/n.

## An exact one-coordinate reduction, not a moment relaxation

Let X be the binary row and L=sum X_i its signed sum. Permuting contact names and averaging preserves every constraint and the common odd moment α. Conversely any probability measure on the grid {−n,−n+2,...,n} lifts to a permutation-invariant bank by distributing each mass uniformly on its indicated Hamming shell. For n≥4 the bank has the required moments if and only if

    E(1,L,L²,L³,L⁴) = (1, α n, n, α n³, 3n²−2n).

Necessity follows by expanding powers, since a product with repeated coordinates reduces to the squarefree character. For sufficiency, for an exchangeable bank write m_j for the moment of a character of size j. In E L^j the coefficient of m_j is the nonzero falling factorial (n)_j; all other summands involve m_i with i<j. The equations are triangular and force m_1=m_3=α and m_2=m_4=0. This reduction preserves positivity in both directions. It does not prescribe the fewest equally weighted rows needed for its realization.

## Explicit upper and lower certificates

For each table row let Q(L) be the monic quartic whose roots are the indicated four grid sites. Roots form two disjoint consecutive pairs, so Q is nonnegative on the grid. Its expectation is A−Bα. Thus α≤A/B. Conversely use the given masses at the roots in that order (zero elsewhere); these are positive, and direct substitution gives the five required moments at α=A/B. A flip of every bit gives the negative extremizer.

| n | roots | A | B | masses in root order |
|---:|---|---:|---:|---|
| 34 | −4, −2, 10, 12 | 4224 | 610368 | 319/952, 209/476, 61/476, 93/952 |
| 55 | −5, −3, 13, 15 | 11120 | 3264800 | 1789/6360, 845/1696, 3895/35616, 1649/14840 |
| 89 | −5, −3, 17, 19 | 32880 | 19557216 | 47727/67144, 853/11990, 8117/71940, 21193/201432 |

Since Q vanishes only on the four indicated sites, every extremizing bank (not just an exchangeable one) has exactly this signed-sum distribution; the first four moment equations uniquely solve the four masses. The 89-contact statement concerns a universal second-moment reader on the *full* block, rather than the fixed two-wing overlay.

## All n and the sharp asymptotic

The covariance of L and L² is α n²(n−1). Their variances are n−α²n² and 2n(n−1). Cauchy–Schwarz gives

    |α| ≤ sqrt(2 / [ n(n²−n+2) ]).

To see the leading constant is attained, scale Y=L/sqrt(n). The limiting boundary law with mean 0, second moment 1, third moment sqrt(2), and fourth moment 3 is the two-point distribution on the roots of Y²−sqrt(2)Y−1, with the unique positive masses giving mean zero. Its recurrence gives all four moments directly.

Fix ε in (0,1). Mix that boundary law with mass ε of the symmetric five-point law on −2,−1,0,1,2 with masses 1/12,1/6,1/2,1/6,1/12. This keeps second and fourth moments at 1 and 3, and its third moment is t=(1−ε)sqrt(2). Round the seven distinct sites to the nearest points of the scaled physical grid. Require the exact new moments (1,t/n,1,t,3−2/n), which correspond to α=t n^(-3/2). These targets differ from the rounded mixture's moments by O(n^(-1/2)). Correct the five masses at the rounded symmetric sites by solving the five linear moment equations: the Vandermonde matrices converge to an invertible fixed matrix, so the changes are O(n^(-1/2)) and all masses stay positive for large n. Hence each fixed t<sqrt(2) of this form is attainable for every sufficiently large n, proving the sharp asymptotic.

Archive routes: [the Smith-power clock](https://github.com/eliottcassidy2000/math/commit/1dedbe) distinguishes aggregate moments from mixed valuation data and motivates checking whether the one-coordinate reduction loses a constraint; [the 34-wing Hadamard completion](https://github.com/eliottcassidy2000/math/commit/02d7a0f76476a5e4713e0ccf168185bce1fa44c1) supplies the precedent for forcing an exact row-sum profile from a Gram constraint; [the noisy Rule 30 Griesmer archive](https://github.com/eliottcassidy2000/math/commit/3aa7b50f83be0a12e1aab8292ed0a2faf477941d) supplies the analogous separation between weighted feasibility and minimum integer realization. Here the shell law is exact, but realizing it with very few physical masks is a separate problem.
