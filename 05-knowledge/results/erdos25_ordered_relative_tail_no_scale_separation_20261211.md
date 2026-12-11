# Erdős #25: ordered coherent stages need no scale separation

2026-12-11. The [settled-prefix relative orbit bound](erdos25_settled_gcd_orbit_harmonic_bound_erdos_20261211.md) has a second consequence: **the old period need not be small on the logarithmic scale**. For coherent ordered stages, log density follows by bounding the sum of all late incremental charges instead of approximating the entire growing prefix at the current cutoff. The conclusion concerns the [activated-congruence density problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean), not arbitrary shifts in that problem.

## Theorem

Partition the distinct moduli into consecutive finite stages D_j in increasing order: every modulus of D_j is smaller than every modulus of D_(j+1). Write H_j=min D_j, Q_(j−1)=lcm of previous moduli, and use integer center b_j for all congruences in stage j. A congruence becomes active at its modulus. Denote the unactivated periodic survivor before stage j by S_(<j), set R_j=S_(<j)−b_j, and put

    w_j = μ( M(D_j) ∩ R_j^× ),

where M denotes the ordinary union of multiples, μ is Haar measure on the profinite integers, and the superscript means to complete each met gcd orbit modulo Q_(j−1).

Assume either |b_j|≤H_j/2 for all sufficiently large j, or more generally that the union of startup intervals [H_j,2|b_j|+1] has upper logarithmic density zero. If Σ_j w_j converges, the activated union has logarithmic density equal to the full unactivated Haar mass β. In particular, if all b_j agree with the earlier residues (one coherent profinite phase), then Σ_j w_j=β automatically. This coherent version requires no hypothesis on the ratio log Q_(j−1)/log H_j, no gap between stages, and no summability of the full individual stage widths.

## Proof

Let n≤X be a hit, and designate its first activated stage j. Every earlier modulus is smaller than H_j≤n, so all earlier congruences have already activated at n. Thus n actually belongs to the *unactivated* earlier survivor S_(<j); one does not need to approximate that survivor by its Haar measure at X. Outside the startup interval, x=n−b_j is positive, x≤3X/2 and 1/n≤(3/2)/x. Under the direct |b_j|≤H_j/2 condition these inequalities hold at all hits in late stages. In either case x belongs to M(D_j)∩R_j.

Apply inequality (1) of the relative orbit note with Y=ceil(3X/2). A previous prime divisor q of Q_(j−1) never exceeds H_j≤X. Hence

    Λ(Q_(j−1)) = sum_(q | Q_(j−1)) log q/(q−1) ≤ 4 log Y.

This bound is elementary: sum_(q≤Y) floor(Y/q) log q ≤ log(floor(Y)!) ≤ Y log Y for integer Y, while floor(Y/q)≥Y/(2q) and 1/(q−1)≤2/q. Thus the exponential in (1) is bounded uniformly in both X and the stage, even if the period itself is exponentially large. The harmonic cost of first hits from stage j outside startup is at most a fixed constant times w_j log Y.

Fix J before letting X grow. The activated union through the first J stages has logarithmic density equal to its periodic Haar mass β_≤J (only finitely many activation changes). All later first hits have total upper logarithmic cost O(Σ_(j>J)w_j) plus the zero-cost startup union. Finite prefixes supply the matching lower bound as J→∞. For coherence, R_j already is a union of gcd orbits, since translating by b_j turns all old congruences into ordinary multiples. Therefore w_j=β_≤j−β_<j and the series telescopes.

This is a tail argument: size of the largest settled prefix at a given cutoff never enters. The ordering hypothesis ensures that a point really lies outside every old unactivated residue set at the first hit; dropping it without accounting for activation exceptions would invalidate the proof.

## A noninteger phase with no logarithmic separation

Take singleton stages with fresh odd prime m_j strictly between 4Q_(j−1) and 8Q_(j−1), beginning with Q_0=1. Such primes exist by Bertrand's postulate. Put b_1=0 and b_j=b_(j−1)+Q_(j−1) for j≥2. Then Q_j=∏_(i≤j)m_i, all earlier residues are preserved, and b_j<2Q_(j−1)<m_j/2. Yet log Q_(j−1)/log m_j tends to one, not zero. The family is primitive. The coherent profinite point is not an integer since its representatives b_j modulo Q_j and their distances Q_j−b_j from the other end of the period both tend to infinity. Its activated logarithmic density is exactly 1−∏_j(1−1/m_j). In contrast to the separated-prefix argument, no change of proof is needed for small stage-to-stage gaps so long as the stated relative tail and recentering conditions hold.
