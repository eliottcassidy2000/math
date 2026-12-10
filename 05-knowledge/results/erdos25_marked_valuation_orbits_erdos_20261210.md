# Erdős #25: exact valuation rules with a marked unit conductor

**Status:** PROVED deterministic uniform harmonic upper bound, and
logarithmic density in the marked-orbit model. The unrestricted singleton
problem [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) is OPEN.
Combines the [general valuation-orbit theorem](erdos25_general_valuation_orbit_harmonic_erdos_20261210.md)
and the [fair-prime phase reservoir](erdos25_uniform_harmonic_reservoir_erdos_20261210.md).

At a cutoff X, fix a modulus D, and for each active m_i≤X take a rule
`gcd(n,m_i)=g_i AND u_D(n) in R_i`,
where g_i|m_i, R_i is any subset of (Z/D)^×, and u_D(n) is the residue
of n after removing its full prime-power factors at primes dividing D.
These two conditions start at n≥m_i. Let W_X denote the undelayed
Haar mass of the union, using the CRT unit part for the Haar version
of u_D. Put L=log log X and assume D≤exp(sqrt L). Then uniformly
`
 (1/H_X) Σ_{n≤X} 1_{any active rule hits}/n
   ≤ W_X + O(log(D+L)/sqrt L) + o(1).
`

## Proof

Take z=(log X)^2 and independent geometric valuations G_p for p≤X,
with N their product. Conditional on N≤X this is the exact harmonic
law, and P(N≤X)=H_X∏_{p≤X}(1−1/p) is bounded away from zero by
Mertens' product formula. All primes dividing D are below z.

At each formal mark r in (Z/D)^×, fix which rule labels R_i pass,
and relax high exact valuations to lower thresholds as in the
valuation-orbit theorem. Write F_r for the resulting union indicator:
it is increasing on the high valuations for each fixed low vector.
The function to bound in the independent product is
`F_{u_D(N)}(G)·1_{N≤X}`. Replacing the moving mark u_D(N) by an
independent uniform mark would allow the earlier theorem, but they
are not independent in this arithmetic product.

Use the previously established fair-bit reservoir argument on primes in
[exp(exp(2 sqrt L)), X] with the independent geometric parameter 1/p.
These primes exceed z. For each prime extract an independent fair
{0,1} valuation flag of probability 2(1−1/p)/p; conditional on all
flags and all nonflag coordinates the flagged bits are independent.
The Siegel–Walfisz and character argument applies as before: with
probability 1−o(1) there are M≍L flags, and a uniform k-subset R
of them, k=ceil(C log(D+L)), mixes the full unit phase pointwise
to (1+o(1))/φ(D) except on an o(1) fraction of subsets. The reservoir
estimates require only geometric flag probabilities comparable to
1/p, so no soft zeta cutoff is used here. The case D=1 needs no
reservoir.

For such a subset, replace F_r by its value with all R bits forced
to one, and the N≤X test by its value with them forced to zero.
This product envelope dominates `f_r=F_r·1_{N≤X}`, and does not depend
on the random R bits. Each reservoir prime supplies its own unit
multiplier, so pointwise phase mixing bounds the physical marked
expectation by (1+o(1)) times the **average over all r** of their
envelope expectations. Exceptional flags or subsets cost o(1) on
the total marked event, without a factor φ(D). Averaging over
uniform R, the forcing cost for each r is O(k/sqrt M), by the
binomial total-variation comparison from the reservoir lemma:
forcing k coordinates shifts the exchangeable Hamming-weight
law by at most k relative to the same Bin(M−k,1/2) law. Apply that
comparison separately to F_r and the cutoff. The bound is uniform
in r and hence still O(k/sqrt L) after phase averaging.

Divide by P(N≤X). For each fixed r, the harmonic expectation of
the relaxed union is at most its product Haar mass plus
O(log z/log X) by conditioning the high vector on the product
cap and using Kubilius on the low vector. Restore the high exact
tests using the first positive witness at that r: previous misses
are decreasing and the shifted product fails the witness's exact
constraints with probability at most log X/(z log z). Finally, on
a Haar profinite integer, u_D is uniform and independent of all
valuations: each p-adic unit is independent of its valuation,
and the contributions of other primes dividing D only translate
the unit record by a factor fixed by those valuations. Therefore
the averaged original product mass is exactly W_X. ∎

## Consequences

For a sequence of such rules, allow a common conductor D_X at each
cutoff, containing all unit conductors of the active rules. The same
bound gives logarithmic density W if log D_X=o(sqrt(log log X)).
Fixed prefixes are periodic because any rule involving u_D on its
gcd orbit only needs the relevant unit digits at a depth determined
by the rules, with one caveat: the definition using the full unit
part at an *unbounded* valuation is not finite-periodic. In that
case cap each valuation at the finitely many marked primes. The
discarded set is contained in finitely many sets of multiples of
arbitrarily high prime powers; their logarithmic density and Haar
mass both tend to zero. The capped rules are periodic, which is
enough for the lower bound.

For changing conductors, unit tests can equivalently be specified
using the **individual** local unit n/p^{v_p(n)} modulo each
p-power dividing the rule conductor. Reexpress them in u_{D_X}
using offsets determined by the low valuation vector (all marked
primes lie below z). This permits arbitrary subsets of local
unit tuples, not a single phase. The proof applies unchanged:
for fixed low valuations the allowed formal phases are fixed,
so F_r is still increasing on the high vector.

For ordinary singleton residue rules the required p-adic unit digits
are mod p^{v_p(m_i)-v_p(gcd(a_i,m_i))} when that exponent is positive.
Thus a sufficient common conductor is the lcm of the active reduced
labels m_i/gcd(a_i,m_i), consistent with prior small-label examples.
The new orbit statement additionally allows arbitrary exact
large-prime valuations and arbitrary subsets of marked phases.
An unbounded collection of high-prime unit marks is not controlled.
