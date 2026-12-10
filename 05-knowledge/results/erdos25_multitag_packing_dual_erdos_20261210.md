# Erdős #25: exact finite dual for packing multiple tags

**PROVED, conditional density criterion; FINITE-EXACT packing.** The [single-tag dilation estimate](erdos25_multiplicative_tag_packing_erdos_20261210.md) extends to a finite mask of tags. The best common gain obtainable using only destination-residue capacities has an exact finite linear-programming dual. It depends on which residues are prescribed, not just how many. For a coset of a unit subgroup there is a closed formula, even at composite modulus.

## 1. Pack the tag mask

Fix modulus \(E\) and a nonempty set \(R\subset\mathbb Z/E\). Let \(T\subset[1,Y]\) lie in an upward closed set \(B\) (closed under multiplication by positive integers) and have residues in \(R\). Write \(T_r=T\cap(r\bmod E)\). For each \(r\in R\) and \(1\le k\le E\), put a nonnegative weight \(\lambda_{r,k}\) on the map \(T_r\to kT_r\), and impose

    Σ_(r,k: kr=s mod E) λ_(r,k) ≤ 1   for every residue s.

A packed integer \(v\) can be hit at most once by a fixed map, and only maps targeting its residue can hit it. Thus its total weight never exceeds one. All packed integers lie in \(B\) and are \(\le EY\), proving

    Σ_r (Σ_k λ_(r,k)/k) Σ_(t∈T_r)1/t ≤ Σ_(v≤EY, v∈B)1/v.

Let \(G_E(R)\) be the maximum of the minimum, over \(r\in R\), of the coefficients \(\sum_k\lambda_{r,k}/k\). This number is positive (using only \(k=1\) gives 1). For any destination \(s\) and tag \(r\) that can reach it, let \(m(s,r)\) be the least \(k\in[1,E]\) with \(kr=s\); set \(1/m=0\) when unreachable. The exact dual is

    G_E(R) = min_(π≥0, Σ_r π_r=1) Σ_(s mod E) max_(r∈R) [π_r / m(s,r)].

To see this, write the minimum of the coefficients as minimization over the tag probability simplex and apply finite linear minimax. For fixed \(\pi\), optimize each destination capacity independently, allocating it to the best \(\pi_r/k\) and hence to a least multiplier. This dual is for residue-capacity packing, not a lower bound on what arithmetic overlap estimates could ultimately prove. For a single tag \(r\), it recovers \(H_{E/\gcd(r,E)}\) exactly.

## 2. Coset formula at any modulus

Suppose \(R=aH\) with \(a\) a unit and \(H\) a subgroup of \((\mathbb Z/E)^\times\), of size \(q\). Let \(O\) range over the orbits of multiplication by \(H\) on **all** residues, including nonunits and zero. Write \(k_O\) for the least positive representative of \(a^{-1}O\) in \([1,E]\). Then

    G_E(aH) = (1/q) Σ_O |O| / k_O.

For the lower bound, set \(\lambda_{r,k_O}=|O|/q\) for each \(r\in R\) and each orbit \(O\). The map \(r\mapsto k_O r\) hits each point in \(O\) exactly \(q/|O|\) times, so each destination capacity is exactly filled. Every tag gets the same gain. For the upper bound use the uniform tag law in the dual: for \(s\in O\), the multipliers to \(s\) from \(R\) range over \(a^{-1}O\), so the best reciprocal is \(1/k_O\). At prime modulus, the nonzero orbits have size \(q\) and the zero orbit adds \(1/(Eq)\). At composite modulus the stabilizer multiplicity cannot be dropped.

Example: \(G_7(\{1,6\})=40/21\) by the coset formula. But \(G_7(\{1,2\})=121/70\), although both tags are units and there are two of them. For the latter, the dual law gives tag 1 weight \(2/3\), found exactly by evaluating the breakpoints \(m(s,1)/(m(s,1)+m(s,2))\) and the endpoints. Thus a cardinality-only allowance is not exact even at 7.

## 3. Deterministic #25 criterion with grouped tags

Allow countably many groups \(j\), each using one affine \(t=a_jn+b_j\) (\(a_j\) a positive integer), one tag modulus \(E_j\), and a tag mask \(R_j\). Within that mask, at tag \(r\) allow an arbitrary set of partner divisors, so there need not be a common rectangle of pairings. A rule is the singleton congruence obtained by imposing its tag and its partner divisor \(d\mid t\); keep its actual original activation modulus \(m\ge\max(a_j,E_j,2|b_j|/a_j,2)\). Let \(\beta_j\) be the Haar measure of the union of multiples of **all** the partner divisors in that group across its tags. Then the sufficient bound is

    Σ_j a_j β_j / G_(E_j)(R_j) < ∞.

At a harmonic cutoff \(X\), active points have \(t\asymp a_jn\); \(a_j,E_j\le X\), so the packed height is \(\le 3X^3/2\). The harmonic cap for the upward union of multiples bounds the packed sum by \(C\beta_j H_{\lfloor 3X^3/2\rfloor}\). Divide by \(H_X G\) and pay the \(a_j\) weight comparison. Within each fixed group the unit chart is finite: the tag is modulo \(E_j\), and \(d\mid t\) is a valuation-only test. Its valuation primes are \(\le m\) because the periods in \(n\) divide \(m\) after cancelling the common factor with \(a_j\), and \(a_j\le m\). The [affine prefix argument](erdos25_weighted_affine_rail_cover_erdos_20261210.md) gives finite-prefix approximation within the group. Summing the uniform cost discards all but finitely many groups; the remaining finite prefixes have the original Haar densities.

For all-unit masks a simple feasible assignment \(\lambda_{r,k}=1/|R|\) gives \(G\ge H_E/|R|\). Thus combining tags never costs more than treating the tags separately **with the same common envelope**. If their actual separate envelopes are much smaller, separate packing or the [two-sided orientation cut](erdos25_bipartite_harmonic_orientation_cut_erdos_20261210.md) may do better. Unrestricted #25 remains open.

## Transfer ledger

The arithmetic proof uses the original activation, a joint destination-capacity constraint, and multiplication only on the upward envelope, not on the rule itself. An archival analogue is [the balanced choice network](balanced_choice_network_quotients_20261021/review/AUDIT.md): formal incidence is not interchangeable with the balanced mass assigned to it. Today's mixed Artin carrier compositions likewise motivated checking what a composition preserves, not assuming that union of single-tag certificates preserves congestion. No assertion about Artin descent is used.
