# Erdős #25: a fractional divisor envelope for arbitrary negative anchors

This combines the seminar's [linear negative-anchor budget](https://github.com/eliottcassidy2000/math/blob/b6cbbe07ae3c44c0d2e8b6d9a0676f7123d936de/05-knowledge/results/erdos25_linear_negative_anchor_budget_erdos_20261210.md) with a separate, purely periodic upper comparison. It also gives a natural-density result for saturated groups. Neither is a solution of Erdős #25 in full generality.

An active rule (q,b) contributes n≥q, n≡b mod q. Its unactivated version is the corresponding profinite cylinder. Groups below have a common integer anchor b<q for their moduli, as in the linear theorem; the envelope lemma itself needs no common anchor.

## Fractional envelope at the scale X

Given any collection D of rules, choose nonnegative weights w(d,r) on residue cylinders d≥1, 0≤r<d. The finite covering constraints at height X are, for each rule (q,b) in D with q≤X,

    sum_{d|q} w(d,b mod d) ≥ 1.

Let τ_D(X) be the infimum of Σ w(d,r)/d. Only d≤X matter, so this is a finite linear program. If L_D is the activated union, then

    # (L_D ∩ [1,X]) / X ≤ τ_D(X),
    (1/log X) Σ_{n≤X, n∈L_D} 1/n ≤ (1+1/log X) τ_D(X).

Indeed a covered n is at least q, hence at least every d in the constraint for its witnessing rule. The weight is therefore a pointwise majorant by cylinders truncated below d. In a truncated cylinder n=r+kd one has k≥1. Its counting mass is at most X/d and its reciprocal mass is at most H_{floor(X/d)}/d, with H_m≤1+log m. This works even if different anchors borrow the same cylinder: the weight for that cylinder is paid only once. The finite dual maximizes Σ y(q,b) subject to Σ_{(q,b): d|q, b≡r mod d} y(q,b)≤1/d and y≥0. Only distinct pairs (q,b mod q) are needed. Thus an economical comparison is a finite divisor-incidence problem, not an estimate involving the largest negative anchor.

## Two interchangeable tail estimates

Partition the groups into sets A and D. Write D_{>J} for the rules in groups after index J on the D side. If

    Σ_{j∈A} K_j θ_j < ∞,
    lim_{J→∞} limsup_{X→∞} τ_{D_{>J}}(X) = 0,

then the original activated union has logarithmic density equal to the Haar measure of the full unactivated union. Here Q_j is the least modulus, θ_j the zero-residue group mass, and K_j=1+max(0,−b_j)/Q_j. For fixed J the finite list of retained groups has the correct log density: each fixed translated multiple group is approximable in upper logarithmic measure by finite rule subunions, by the Dirichlet argument of the cited linear theorem. This implies the same approximation for the finite union, regardless of overlaps. The A-tail has upper log measure bounded by an absolute constant times the remaining linear budget; the D-tail has the bound above. The lower limit follows from finite periodic subunions, since activation changes only finitely many points for each finite subunion.

If all groups instead have natural density with the stronger property that finitely many of their rules approximate them in upper natural density, then the second condition alone (D all groups) yields natural density equal to the full Haar measure. This is not an assertion that each arbitrary multiple group has natural density.

## Saturation gives the stronger property for free

A group is saturated in a finite divisor envelope if there is a finite set of divisors D_j such that each original modulus in the group is a multiple of some d∈D_j, and its group Haar mass θ_j equals the Haar mass of the envelope union ⋃_{d∈D_j}{n≡b_j mod d}. For each fixed group, the envelope is finite periodic, while finite subsets of original rules give periodic lower approximants with density increasing to θ_j. Their upper-density difference vanishes by subtraction from the envelope. Hence this group has exactly the required natural approximation.

Consequently saturation in finite envelopes together with Σ_j Σ_{d∈D_j}1/d<∞ gives the full natural-density result with *no* bound at all on negative shifts. Finite envelopes may even be counted across groups via the fractional tail condition instead of that sum. A common simple certificate of saturation for an envelope divisor d is the presence of all moduli d r as r runs through a set of distinct primes with divergent reciprocal sum: conditioned on d | n−b, the variable (n−b)/d has the independent Haar valuation tails. The full fiber is covered up to a Haar-null set. Taking one such certificate for every envelope divisor is sufficient, not necessary.

## Strict separation even with distinct moduli and nonsummable reciprocals per group

For j≥1 use d_j=4^j, b_j=d_j/2−d_j² and moduli d_j r for all odd primes r. The moduli are distinct globally (the exact 2-valuation is 2j). Each group is saturated in its one-cylinder envelope, the class d_j/2 modulo d_j. Those envelopes are disjoint (exact 2-valuation of n is 2j−1), so the activated union has natural density Σ_j 1/d_j=1/3. But Q_j=3d_j, θ_j=1/d_j and K_j θ_j→1/3. The linear test diverges for this grouping even though every group's density is completely insensitive to its negative shift. It would be incorrect to conclude this separation for every possible regrouping.

The two proofs retain different data: the Dirichlet comparison retains the common signed anchor and Haar mass, whereas the divisor envelope keeps only residue addresses at the divisors that actually furnish a counting majorant. In the overlap, use the smaller bound rather than inheriting the absolute height of a shared anchor.
