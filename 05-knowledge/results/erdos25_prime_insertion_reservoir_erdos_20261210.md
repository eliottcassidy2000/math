# Erdős #25: insert actual primes instead of forcing phase bits

**Status:** PROVED deterministic harmonic upper comparison for marked
valuation rules with few positive tests in a high-prime band. The
common phase group may now be large; no Fourier-weight bound is
required. Unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
remains OPEN.

Let L=log log X and fix 0<η<1/2 and 2η<b<1. For active
m_i≤X, a rule has gcd(n,m_i)=g_i and an arbitrary predicate of
the normalized p-adic units on a common conductor
`D≤exp((log X)^η)`. Put Y=exp((log X)^b). Assume for all these
rules that the number of primes p∈(Y,X] dividing g_i is at most
r_X=o(L). Then the harmonic count of the activated union is at
most its undelayed Haar union measure plus o(1), uniformly
subject to these hypotheses. Applying this at every large
cutoff yields logarithmic density in this class.

## Insertion coupling

Work before the product cap, with independent geometric valuations
G_p for p≤X, and N=∏p^{G_p}. Let S be the primes in (Y,X],
`λ=Σ_{p∈S}1/p≍L`. The cap N≤X gives the exact harmonic law
and has probability bounded away from zero. Relax the high
exact valuation tests p>(log X)^2 to lower thresholds, as in the
[valuation-orbit theorem](erdos25_general_valuation_orbit_harmonic_erdos_20261210.md).

For j=o(L^{1/4}), draw j distinct ordered primes from S with mass
proportional to the product of their reciprocals, independently
of N. Let N⁺ be N multiplied by their product. The resulting
law is within o(1) in total variation of the original product.
Indeed its density ratio is (M)_j/E(M)_j, where M counts
the distinct S primes present in the resulting integer.
For each proposed tuple the insertion changes its probability
by the factor ∏p, cancelling the tuple weight; given N⁺
the inserted tuple is therefore uniform among its ordered
distinct S primes. Also `E(M)_j=λ^j(1+o(1))` by comparing with
independent prime draws of mass (1/p)/λ, whose chance of a
repeated prime is ≤O(j²/(Yλ)). The concentration event
`|M−λ|≤λ^{3/4}` has probability tending to one, and on it
`(M)_j/λ^j=1+o(1)`. Since the density ratio has mean one,
this gives total variation o(1).

At an N⁺≤X that hits a relaxed rule, choose one witness using
only the final integer. If none of the inserted primes is a
positive test of this witness, removing their valuations
does not destroy the relaxed valuation tests. The probability
of losing the witness, conditional on the final integer
with M≥λ/2, is at most `2j r_X/λ`. Low valuations do not
change. Keep its *final* marked phase even after deleting
these valuations; the base integer N still satisfies N≤X.
Thus the physical event on the inserted integer is bounded
by the relaxed event on the **original valuations with an
independent prime-product phase shift**, plus the stated
witness-loss and total-variation errors. This deletion step
uses the uniform posterior of the tuple; the witness need not
have been chosen independently of the physical phase.

## Mixing the phase by drawing prime identities

Let μ be the distribution modulo D of one reciprocal-weighted
prime from S. In this conductor range the effective
[Page prime progression theorem](https://doi.org/10.1112/plms/s2-39.1.116)
and partial summation give, uniformly over reduced classes,
`μ(a)= (1−β_X χ_*(a)+o(1))/φ(D)`,
with a possible primitive real exceptional character induced
modulo D, and 0≤β_X≤1 after a harmless o(1) adjustment.
If there is no exceptional character set β_X=0.
Indeed the weighted exceptional term has this sign, and
the uniform exponential error survives summing over the
characters because b/2>η. A possible exceptional zero can
be fixed at the lower endpoint Y; where it falls outside
the upper-end zero-free window its term is absorbed in the error.

Use t independent packets, each drawing one or two primes with
equal probability (all draws initially independent).
For the approximation `ν(a)=(1−β_X χ_*(a))/φ(D)`, the law
`(ν+ν*ν)/2` has just one possible nonconstant multiplier
`(β_X²−β_X)/2`, of magnitude at most 1/8. After t packets
the phase is o(1) from Haar if t→∞ slowly enough, by contraction
of total variation in convolution. Conditional on packet counts,
switching to distinct primes costs o(1) by the collision bound.
All these primes exceed D, so insertion multiplies the
normalized unit mark by their product.

Choose t→∞ so slowly that `t=o(L^{1/4})` and
`t r_X/L→0`. The original capped harmonic event is now
bounded by the relaxed valuation event averaged over an
independent Haar unit mark, with o(1) error. Apply Harris
under the cap and Kubilius for the low valuations; restore
the high exact tests using the first-positive-witness estimate
at a formal phase. This returns the original undelayed Haar
mass plus o(1), completing the proof.

**Boundary.** This spends the number of positive tests on a
witness, not the Fourier norm or the number of active rules.
There is no such small-positive-support guarantee for arbitrary
gcd labels: a first witness may need most of the high primes
present in the integer. Also a huge joint phase conductor is
not mixed by the prime progression input above. Thus the
method handles a different structured case, not the full
quenched conditional mean.

## Addendum: only intersection conductors need fit the reservoir

The common conductor can be removed in a bounded-overlap regime.
At each relaxed valuation vector v, let T_v count its passing unit
predicates, and let W_v be their formal Haar union mass. Suppose
there is an odd k (allowed to grow) such that:

* the lcm of the unit conductors in every intersection of at most
  k eligible rules is ≤exp((log X)^η), for the same fixed η<1/2;
* uniformly in v,
  `E binom(T_v,k+1)=o(1)` and
  `Σ_{j=1}^k E binom(T_v,j) = O(1)`.

Keep the sparse positive-test hypothesis for the witness deletion.
After a successful deletion the target is still a Boolean union at
the base valuation vector. At this point we can switch back to iid
prime packets at o(1) cost by the tuple collision estimate, *before*
applying a potentially unbounded polynomial. Under iid packets the
phase on each allowed intersection conductor is within 1+o(1)
pointwise of uniform, uniformly in the conductor. To see the relative
form, the single-prime law differs from
`(1−β_X χ_*)/φ(D)` in sup norm by o(1)/φ(D); convolving
probability measures preserves that scaled error and t telescoping
steps cost t times it. The one-or-two-prime packets suppress the
exceptional multiplier as before. Consequently conditional on the
base integer, each intersection probability equals its Haar
probability with relative o(1) error, and a disjoint CRT intersection
has both probabilities zero.

Apply the odd Bonferroni majorant of the union. Its cumulative
comparison cost is o(1) times the displayed sum of factorial moments
and its Haar excess is at most E binom(T_v,k+1). This yields a
uniform upper bound W_v+o(1) without mixing the full phase group.
All other steps of the insertion argument are unchanged.

For example, conditional on each relaxed chart the predicates may
be independent, with total Haar probability bounded by C. The
factorial moments are then ≤C^j/j!, and k can grow arbitrarily
slowly subject to the intersection conductor condition. This handles
independent phase ORs with a large joint conductor and large Fourier
weight, even when coupled to the high valuation gates of a sparse
positive witness. Without the moment certificate the same argument
does not handle an arbitrary overlapping OR.
