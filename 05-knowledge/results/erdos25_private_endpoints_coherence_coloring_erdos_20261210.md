# Erdős #25: color the compatibility defect of private endpoints

**Status:** PROVED restricted endpoint nullity; the unrestricted
[private-endpoint problem](https://erdosproblems.ai/wiki/research/erdos_25/unresolved_estimates#private-witness-reduction-for-endpoints)
and [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remain OPEN.

Let m_i be distinct increasing moduli and r_i≥m_i positive
endpoints, with r_j not congruent to r_i modulo m_i for every
i<j. (Global private witnesses satisfy this one-sided condition.)
All bounds below concern endpoints r_i≤X and do not require
an upper bound r_i≤K m_i.

## Fractional compatibility coloring

Put an edge between two rules if their cylinders are incompatible,
i.e. gcd(m_i,m_j) does not divide r_i−r_j. For a coherent
subfamily (an independent set), its moduli form a primitive set:
if m_i|m_j with i<j, compatibility implies
r_j≡r_i mod m_i, contradicting the endpoint condition.
Apply [Behrend's finite primitive-set bound](https://www.renyi.hu/~p_erdos/1967-10.pdf)
to each independent set. If the endpoint graph has fractional
chromatic number K_X, multiply those bounds by a fractional
coloring's weights and sum. Each vertex is paid for at least
once, so
`
  Σ_{r_i≤X} 1/r_i ≤ Σ_{r_i≤X} 1/m_i
     ≪ K_X log X / sqrt(log log X).
`
Thus a sub-sqrt(log log X) fractional compatibility palette
forces logarithmic endpoint nullity. A common profinite label
is one color, regardless of its least integer height.

## Localized incompatibility, with arbitrarily deep digits

Suppose all incompatibility is carried by a fixed finite set S
of primes: the congruences are globally compatible on every
prime outside S, while inside S phases and exponents are
unrestricted. Then the endpoints have logarithmic density zero,
without a bound on the global number of compatibility colors.

Write m=d q with d S-smooth and q coprime to S. For fixed d,
partition further by the endpoint residue modulo d. If q|q'
in one such chart, the congruences agree at the S-part d by
construction and at the off-S smaller modulus q by the
compatibility hypothesis. This contradicts the endpoint condition.
Thus the q's in that chart are primitive. Up to a cutoff D on
the core d, the finite primitive-set bound gives
`
  Σ_{r_i≤X, d_i≤D} 1/r_i
      ≪ (log X)/sqrt(log log X) ·
         Σ_{d≤D, S-smooth} (# occupied d-charts)/d .
`
The formula also holds when a chart consists only of q=1,
by incrementing the absolute constant. For the complementary
cores, distinctness of complete moduli gives
`
  Σ_{r_i≤X, d_i>D} 1/r_i
      ≤ H_X · Σ_{d>D, S-smooth} 1/d .
`
Fix D while X→∞; only finitely many charts occur. Then let D
increase; the smooth-core sum converges to a finite Euler
product because S is fixed. This proves the claimed nullity.

The same estimate works for a moving S_X if the displayed
weighted chart count is o(sqrt(log log X)) and the smooth-core
reciprocal tail is o(1) at suitable D_X. One may use fractional
colors of the *off-S* incompatibility graph within each core
chart in place of a single off-S compatibility class. An
unrestricted system has no known such structural control.

**Connection.** The earlier marked-orbit work isolated low
prime-power charts so that independent high coordinates can
be compared. Here the same chart split isolates divisibility
along a coherent residue ray. The preserved predicate is
comparability of the off-S moduli; the lost data are the
conflicting low labels, retained as finite chart marks.
