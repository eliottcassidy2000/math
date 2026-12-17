# Deterministic quadratic-character controls for the rooted twin-Chowla energy

The [root-conditioned Chowla reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) is a conditional route to the Hardy–Littlewood triangle deficit. [Shannon's odd-modulus prefix energies](https://github.com/eliottcassidy2000/abstract-structures/blob/fe6e26b03b625711cdd60431e5571048906e9f36/abstract-concepts/twin-chowla-root-pooled-quadratic-prefix-energy.md) quantify the missing input. Here are two completely deterministic controls for the test, not substitutes for Liouville in the divisor switch.

Let P(n)=n(n+2), X<n≤2X with n odd, L=log X, and z=exp(L/log L). Define two completely multiplicative signs f_c by f_c(p)=-1 at all p≤z, and f_c(p)=chi_c(p) at p>z, where chi_c is the real quadratic character of Q(sqrt(c)), for c=2 or -1. In this range the latter primes are odd. In particular both controls agree exactly with Liouville on z-smooth integers and with each other on every anchored prime. Both obey every parity constraint obtained by multiplying full row integers P(n) to a square.

* For c=2, the pooled and the named-root **odd-modulus** prefix energies up to Q=X^theta, any fixed theta<1, are O_A(X²/L^A) for every fixed A. This is a deterministic analogue of the earlier random calibration.
* For c=-1, the very same energies are already ≫X²/(log z)^4 at q=1, so fail the target logarithmic budgets. For c=2, adding just one mod-4 sector mark also brings out an energy of that order, already at q=1.

## Finite divisor expansion, with an exact dyadic-sector sign

On odd integers write f_c(m)=chi_c(m)g_c(m). Put S_c={odd p≤z : chi_c(p)=1}. Then g_c(p)=-1 on S_c and +1 elsewhere. With multiplicative coefficients a_c supported on the S_c-smooth integers, a_c(1)=1 and a_c(p^k)=2(-1)^k for p in S_c and k≥1, we have g_c=1*a_c. At odd n there are two distinct 2-adic squareclasses:
    
    P(n) ≡ 3 mod 8 if n ≡ 1 mod 4, and 7 mod 8 if n ≡ 3 mod 4.
    
Consequently chi_2(P(n)) is -1,+1 in those sectors, while chi_-1(P(n))=-1 in both. The two classes freely generate the odd unit squareclass group modulo 8. In particular any exact square-product identity uses an even number from *each* sector, even at orders greater than four. Both characters preserve those identities.

## Truncate without losing rooted energy

Choose fixed 0<eta<1-theta, D=X^eta. Let B consist of odd starts for which the full z-smooth part of P(n) exceeds D. By multiplying one prime factor at a time, any such P(n) has an odd z-smooth divisor D<d≤zD<X. The root count for d is rho(d)=2^omega(d), also for prime powers, and the octave count is O(X rho(d)/d). With delta=log log L/log z, Rankin bounds the total by

    #B << X D^(-delta) prod_(3≤p≤z) [1+2/(p^(1-delta)-1)]
        = O_A(X/L^A).

Indeed the log of the product is O(log L): partial summation with the Chebyshev prime bound gives sum_(p≤z) p^(-1+delta) ≪ log log z + exp(delta log z)/(delta log z) ≪ log L. The first factor buys exp(-eta log L log log L). This is the full-prime-power version of the [small-prime freezing argument](https://github.com/eliottcassidy2000/math/blob/d61492ac77e7a958842d4359f726cc92d5af51a3/research/twin-chowla-random-small-prime-freezing-subpower-cutoff.md).

Replace g_c(P(n)) by its divisor expansion truncated at d≤D. The pointwise difference is zero off B and O(tau(P(n))²) on B. For an odd q, square the sum of the absolute errors on a prefix using Cauchy–Schwarz: one factor is at most the whole pooled occupancy O(X rho(q)/q), the other is O(sum_(n in B,q|P(n)) tau(P(n))^4). After multiplying by q and summing, the error energy is ≪X sum_(n in B) tau(P(n))^6 = O_A(X²/L^A), by Cauchy–Schwarz and fixed divisor moments for n and n+2. This bound also dominates the sum of named-root error energies.

For chi_2 each truncated divisor d leaves at most rho(q)rho(d) odd progressions modulo 2 lcm(q,d), or at most rho(d) when one root modulo q is specified. Its sign alternates exactly inside every such progression because its step is 2 times an odd number. Each signed prefix count is at most one in absolute value. Hence the truncated pooled prefix is O(rho(q) D^(1+o(1))) and the individual named prefix is O(D^(1+o(1))). Summing with weights q costs at most Q² D^(2+o(1)), a power saving; the standard bound sum_(q≤Q) rho(q)^2 ≪ Q log³(3Q) follows by 4^omega(q)≤tau_4(q).

## The missing sector is large on the same cutoff

For q=1, in either fixed odd residue mod 4, uniformly for X≤t≤2X,
    
    sum_(X<n≤t,n in sector) g_c(P(n))
      = (t-X)/4 * M_c(z) + O_A(X/L^A),
    M_c(z) = prod_(p in S_c) (1 - 4/(p+1)).

To see this, use the same truncated expansion. The bad error in the first moment is O_A(X/L^A) by divisor moments. The fixed-divisor count is (t-X)rho(d)/(4d)+O(rho(d)). The endpoint sum costs D^(1+o(1)). The absolute density-series tail is bounded by D^(-delta) times the same Euler product as above with 4 instead of 2, because |a_c(p^k)| rho(p^k)=4. Each Euler factor for the untruncated signed density is 1+4 sum_(k≥1)(-1/p)^k. Its smallest participating prime is at least 5. [Williams's AP Mertens theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives M_c(z) ~ C_c/(log z)^2, C_c>0: the two residue classes of primes for c=2 have total density 1/2, as does the one class mod 4 for c=-1, and the O(p^-2) corrections converge.

Thus the invisible chi_2 projection has a sign-separated bias of that size, and chi_-1 adds the sectors instead of subtracting them. Integrate t in [3X/2,2X] for the lower bounds. The large-prime assignment is different at each scale; no claim of a single infinite f agreeing with Liouville at all of these growing cutoffs is made. The result neither proves nor refutes the actual Liouville criterion. It proves that small-prime calibration and even the full set of square-product identities do not force the needed energy estimate. Marking mod 4 distinguishes a false source of cancellation before testing an analytic route; it is not an additional necessary conjecture for the original transfer.

## Archive bridges

- [Signed Paley negacyclic fold](https://github.com/eliottcassidy2000/math/blob/a47355d3225d4d373094b8968dfa1a257a1870b9/research/paley-signed-cyclotomic-fold-integral-norm-cutoff.md): the sign multiplication across the folded seam is essential. Here the signed and unsigned sums of two honest dyadic sectors are genuinely different observables.
- [Pair-punctured circular-order boards](https://github.com/eliottcassidy2000/math/blob/5b2e14e6bf0c4200f2cff33d97ab93f25e0fb48f/research/carousel-triangle-distance-after-bounded-pair-punctures.md): local four-set laws control the allowed words, not the extra measurement that detects a particular omitted mode. Here all square identities survive either character.
- [Collatz marked Pell pair](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-first-shared-raw-square-survivor-length-32.md): the same marked address must survive two comparisons. Here it is the mod-4 address at the *same start*, not a posteriori regrouping by a favorable sign.
