# Erdős #25: a uniform unit-orbit bound and averaged density

**Status:** PROVED ordinary density for a valuation-only orbit model, plus
L¹ convergence after a common Haar unit rotation of a singleton system.
The unrestricted fixed-residue [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
remains OPEN. Arithmetic input: the classical
[Kubilius total-variation model](https://arxiv.org/html/2608.14190v1#S1.SS1).
Late activation is m≤n throughout.

## Finite late-orbit bound

For a finite family 1≤m_i≤X, g_i|m_i, suppose every prime divisor of
every g_i is at most z, with 2≤z≤X. Put V_i={n:gcd(n,m_i)=g_i}.
Let ν be Haar probability on the profinite integers and
W_X=ν(∪_i V_i), with the valuation interpretation of gcd. Then
`
  (1/floor X) # {1≤n≤X : some i has m_i≤n and n in V_i}
    ≤ W_X + O(exp(-c log X/log z)) + log X/(z log z).
`
There is no restriction on the number of rules, their common period,
or the complexity of the dependence on prime valuations up to z.

**Proof.** Relax every rule by dropping its conditions at primes p>z,
and drop the individual activation thresholds at this cutoff. The
relaxed union is an event on the vector (v_p(n):p≤z). By Kubilius its
arithmetic frequency is at most its Haar probability plus the stated
total-variation error. To compare the two Haar events, freeze the
small-prime vector, and on the relaxed union choose the *first* active
relaxed witness i in any fixed ordering. Under Haar, the untouched
valuations are still independent of this selection. The omitted tests
for this witness all require v_p=0, since g_i has no large prime.
Its conditional failure probability is at most
`Σ_{p>z,p|m_i}1/p ≤ (log X/log z)/z`.
This bounds the difference of the two Haar unions, not the sum of
the differences across all rules. ∎

For an infinite system, assume
`max_{m_i≤X} P⁺(g_i) = X^{o(1)}` (take P⁺(1)=1).
Choose z at least that maximum and at least exp(sqrt(log X)), still
with log z=o(log X). The truncated Haar unions increase to W.
Any fixed finite prefix gives a lower limit W_prefix, since it is
periodic after a finite delay. The bound and monotone convergence
give ordinary density W for the activated union. In particular any
system of rules gcd(n,m_i)=1 activated at m_i has ordinary density
equal to its undelayed Haar mass, regardless of overlap. This includes
unit orbits with many residues per modulus, not arbitrary singleton
rules. No one-sided estimate on a first-kill quotient was assumed.

## A common random unit, not independent residue choices

Take an arbitrary singleton residue family (a_i mod m_i) with
`g_i=gcd(a_i,m_i)` satisfying the same smoothness condition.
Let U be one Haar-random unit in the profinite integers, and rotate
all labels together to U a_i. Let F_X(U) be the proportion of
n≤X hit by the rotated and activated rules. Let W be the Haar mass
of the undelayed singleton sieve. Then F_X→W in L¹ over U.
The corresponding normalized harmonic frequencies also converge in L¹.

For a fixed integer n, write n locally as p^{v_p(n)}u_{n,p}. The vector
(U_p^{-1}u_{n,p})_p is Haar on the product unit group. For any value w
of this vector, select the rules for which, at each p|m_i with
e=v_p(m_i) and ℓ=v_p(g_i)<e, we have
`w_p≡a_i/p^ℓ (mod p^{e−ℓ})`.
Primes with ℓ=e require no unit test. For this w the remaining
eligibility is exactly the valuation orbit V_i and the usual
activation. The representation holds jointly across all rules at
this n; it does not assume independent labels. On a Haar integer the
same valuation and unit coordinates are independent. Integrating the
finite orbit bound over w gives the same uniform one-sided bound
on E F_X, now against the original singleton Haar mass W_X, and
supplies convergence of the mean after using finite prefixes.

For a fixed prefix the arithmetic count differs from its Haar mass
by o(1) uniformly in U: the common period and largest activation
stay fixed, and U is a measure-preserving bijection on that period.
Thus `sup_U (W−F_X(U))_+ → 0` by first taking the prefix long and
then X large. Together with the mean this gives L¹. Partial summation
gives the harmonic version.

**Boundary.** This argument does not turn the mean into a uniform
upper bound over units, and it makes no almost-sure full-sequence
claim. The high-prime witness works because omitted coordinates
need only be zero, a condition with failure probability O(1/p).
A required positive valuation at a large prime reverses that
estimate. The fixed-unit discrepancy and genuinely large
prime divisors of gcd(a_i,m_i) are the two remaining obstructions
to using this route in the original conjecture.

**Connection.** The older project sieve uses marked prime charts
to retain the coordinates where a residue label matters. Rather
than requiring the phases to be compatible, the common unit rotation
separates phases from valuations. Recent work on reserving primes
for cubic phase counts suggested retaining just the needed witness
before spending the large-prime error. The exact Kubilius coupling
here controls the arithmetic valuation chart itself, not just its
Haar error.
