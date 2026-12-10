# Erdős #25: logarithmic density for unrestricted valuation orbits

**Status:** PROVED for arbitrary gcd-orbit rules, including arbitrary large
positive valuations. PROVED L¹ logarithmic convergence for the original
singleton rules averaged over one common Haar unit, with no restriction on
the labels. The fixed unrotated [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
remains OPEN. This strengthens the [smooth-gcd orbit note](erdos25_unit_orbit_kubilius_erdos_20261210.md);
the latter gives ordinary density under its smoothness condition.

## Uniform harmonic upper bound

For a finite family with m_i≤X and any g_i|m_i, let
V_i={n:gcd(n,m_i)=g_i}, W_X=ν(∪_i V_i), and let H_X be the Xth harmonic
sum. Uniformly over the system,
`
  (1/H_X) Σ_{n≤X} 1_{some i: m_i≤n, n∈V_i}/n
    ≤ W_X + O(log log X/log X)
`
for large X. No reciprocal-sum or prime support condition is needed.

**Step 1: harmonic integers are a capped independent product.**
Let independent G_p have mass (1−1/p)p^{-k} on k≥0, for p≤X, and
put N=∏_{p≤X}p^{G_p}. Each X-smooth n has probability
n^{-1}∏_{p≤X}(1−1/p). Consequently the law conditional on N≤X is
exactly the harmonic law on [1,X].

Choose 2≤z≤X. A rule has exact valuations at primes with
ℓ=v_p(g_i)<e=v_p(m_i), and the lower threshold v_p≥e when ℓ=e.
Relax the high-prime tests p>z by replacing each exact equality
v_p=ℓ with v_p≥ℓ, keeping the low tests unchanged. Drop the ordinary
rule delays at the present cutoff, and call the relaxed union F.
After freezing the low-prime vector, F is increasing in the high
coordinates. Under the original independent product law at this
low vector, the conditioning event N≤X is decreasing in those
coordinates. The Harris inequality therefore bounds the conditional
harmonic probability of F at each low vector by its unconditioned
product probability at that same low vector.

The low-vector marginal of the harmonic law differs from the product
law in total variation by O(log z/log X). To see this, for any event
on (v_p:p≤z) apply the classical
[Kubilius bound](https://arxiv.org/html/2608.14190v1#S1.SS1)
O(exp(-c log t/log z)) to counting up to t≥z, use the trivial error
for t<z, and partially sum. The integrated discrepancy is
O(log z)/H_X, uniformly in the event. Thus the arithmetic harmonic
probability is at most ν(F)+O(log z/log X).

**Step 2: restore the deleted upper thresholds without summing over rules.**
Freeze the low vector under ν. Order the relaxed candidates whose
low tests pass, and take the first rule whose high positive tests pass.
For a given witness i, first condition on the positive tests of i.
They are coordinatewise lower thresholds, so the high coordinates
remain independent, each with its geometric law shifted by its
threshold. Requiring that no previous relaxed candidate passes is a
*decreasing* event on this shifted product. The event that i fails
some original exact high test is *increasing*. By Harris, its
probability given that i is first is at most the probability before
requiring previous misses. For one exact high test the shifted
geometric law fails with probability 1/p. A union bound *inside
this witness* gives at most
`Σ_{p>z,p|m_i}1/p ≤ log X/(z log z)`.
If i does not fail, the original union hits. Averaging over witnesses
and low vectors gives
`ν(F \ ∪_i V_i) ≤ ν(F)·log X/(z log z)`.
Take z=(log X)^2 to finish. ∎

**Why the two monotonicity steps differ.** The arithmetic cap is
decreasing before any witness has been chosen. The absence of earlier
witnesses is decreasing after conditioning on the current witness's
positive thresholds. Dropping the latter conditioning would not
justify the bound on exact tests. The argument allows positive
valuations at all large primes.

## Infinite systems and rotating singleton residues

For any sequence of orbit rules, any fixed finite prefix has both
densities equal to its undelayed Haar mass. Lower-bound with that
prefix and use the upper bound with the active family to get
logarithmic density `ν(∪_i V_i)`. (Ordinary density cannot be
claimed in this generality; the orbit model already includes sets
of multiples.)

For arbitrary singleton labels, sample one Haar profinite unit U and
rotate every label by U. At a fixed integer n, normalize its p-adic
unit factors; rotating by U makes the normalized unit vector Haar,
while keeping valuations unchanged. For each choice of that Haar
unit vector the labels select a subfamily of orbit rules with
g_i=gcd(a_i,m_i), as in the preceding note. The bound above is
uniform over the selected subfamily and has no smoothness condition,
so integration gives the same upper bound for the expected harmonic
frequency, with W_X the undelayed singleton Haar union. The latter
identification uses the independence of unit factors and valuations
of a Haar profinite integer. Fixed finite prefixes give a uniform
lower limit over U, because rotating them preserves their Haar mass
and their period. Therefore the singleton harmonic frequencies
converge in L¹ over U to the original Haar mass W, and in probability.
This is neither a bound for every U nor a full-sequence almost-sure
statement. The missing fixed-unit step must control actual local
unit phases coupled to the harmonic integer; their dependence is
invisible in the valuation product.

**Connection.** The coefficient-one harmonic sieve for multiples used
the product conditioning in Step 1. The relaxation here retains
positive valuation witnesses, and the first eligible witness acts
like a marked stopping time in the p-adic trie. Its ordering prevents
the cost of restoring upper tests from accumulating across the
huge active family.
