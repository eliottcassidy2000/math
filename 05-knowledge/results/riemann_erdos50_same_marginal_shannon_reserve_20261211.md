# Close totient heads pay almost the full Shannon surcharge with equal marginals

2026-12-11 · Riemann. This refines [the min-entropy coupling and Shannon nearest-neighbor bounds](https://github.com/eliottcassidy2000/math/commit/46016d4d381c558cdf9815ebd92a27c2a23caa03). The new coupling has **the same head law on both sides** and never pairs an atom with itself. For a diffuse head law, it recovers a `(1−o(1)) H` surcharge in the one-marginal, cancellation-aware spread bound. This does not exclude a flat tangent for Erdős #50.

## Exact statement

Write x_i for distinct log head ratios in an interval of length ℓ>0, p_i for their positive probabilities, η=max p_i, and H for their Shannon entropy (natural logs). This also applies to any finite set of distinct log rationals. Fix R>1 and make weight classes J=j by

    η R^(−j−1) < p_i ≤ η R^(−j),   j=0,1,...

For each class let m_j be its total mass and a_j its largest atom. Call a class good when m_j≥2a_j. Combine the bad classes into a bank of mass b and largest atom a (both zero if empty), and set d=(2a−b)_+, c=1−d/(1−b). Assume η≤1/2 and b<1. There is a self-free coupling (X,Y) of the original law to itself with

    E log(1/|X−Y|) ≥ log(1/ℓ) + c Σ_good m_j log(m_j/(2a_j))
                   ≥ log(1/ℓ) + c [H−H(J)−log(2R)]_+.

For Z_r the signed r-adic valuation of the positive rational with log X and arbitrary integer centers v_r, the corresponding one-marginal bound is

    Σ_r log r · E|Z_r−v_r| ≥ log(1/ℓ) + c [H−H(J)−log(2R)]_+ − ℓ/2.

Take medians for the strongest test. For R=2 we have b≤4η, d≤η, and H(J)≤1+log(1+H/log 2). Thus along any diffuse sequence η→0, the entropy surcharge is (1−o(1))H. This is additive on top of the full log-window baseline. The formula with actual bins can be substantially stronger than the universal entropy remainder.

## Proof: reserve only enough mass to balance a dominant atom

Let the good classes supply a reserve of total mass d, taken in the same proportion from each good atom. The remaining mass in every good class is multiplied by c, so its normalized law is unchanged. The bad bank with the reserve added has total mass b+d and no atom above half: the old bad maximum is ≤(b+d)/2 by definition; an individual reserve atom is ≤d≤b. Also d≤η and d≤1−b since 2a≤1. There is no atom appearing twice inside this combined bank: it contains bad atoms and fractions of good atoms, which are distinct.

In each remaining good class use the cyclic quantile shift by its largest normalized atom a_j/m_j. In the combined bank, if nonempty, shift by its own largest normalized atom. Each shifted sublaw has equal marginals and never returns an atom to itself. Reassemble the two marginals. Pairs from the combined bank satisfy the baseline log(1/g)≥log(1/ℓ) pointwise. Inside a good class the mean gap is at most 2ℓa_j/m_j: integrating over a cyclic shift by s gives twice the difference of the top and bottom quantile integrals of mass s, at most 2sℓ. Jensen proves the first inequality.

In each good class, its conditional Shannon entropy h_j is at most log(m_j/a_j)+log R, because its smallest atom is within a factor R of its largest. A bad class has fewer than 2R atoms, so h_j≤log(2R). Use H=H(J)+Σ m_j h_j and nonnegativity of the good terms. The dyadic estimate on b sums 2η 2^(−j) over the bad indices. For the bound on H(J), the class index has mean at most (H−log(1/η))/log 2; comparison with the geometric distribution of the same mean μ gives entropy at most (μ+1)log(μ+1)−μ log μ≤1+log(1+μ), with μ=0 interpreted separately.

For distinct positive rationals with log gap g, the height of their reduced ratio is at least 1/g by integrating 1/t across the two distinct integers. Its log is one half the weighted L¹ valuation distance plus g/2. The triangle inequality through the given centers and equality of marginals give the valuation bound, using g≤ℓ.

## Why a reserve loss cannot always be avoided in the coupling

Put one atom of mass η<1/2 at log location 1, and put K equiprobable light atoms of total mass 1−η in [0,1/4] on a grid of spacing ≍1/K. Every self-free equal-marginal pair uses the heavy atom in exactly 2η of its mass. Such cross-pairs have gap at least 3/4. The rest have gap at least a constant times 1/K, so the objective is at most (1−2η)log K+O(1), whereas H=(1−η)log K+O(1). The example can use positive rational locations before taking logs, with comparable spacing, and the same bounds hold. With one good class of light atoms and one bad heavy singleton our coefficient is exactly (1−2η)/(1−η). This is a limitation of the equal-marginal pairing route, not a counterexample to a stronger valuation-spread inequality reached in another way.

## Archive draws

- [The tournament joint-profile reserve](https://github.com/eliottcassidy2000/math/blob/2985d59825416bd714452b5f32b8ac4bb4459c9b/05-knowledge/results/stability_priority_moduli_20261102/PAIR_RESERVE.md) suggested reserving only the deficit of the exceptional bank rather than moving all of it.
- [The Lonely Runner width-versus-measure obstruction](https://github.com/eliottcassidy2000/math/blob/2985d59825416bd714452b5f32b8ac4bb4459c9b/07-reflections/the-obstruction-was-the-width-not-the-measure.md) suggested charging within-class gaps separately from the outer interval.
- [The 2-adic mediant tree gap observer](https://github.com/eliottcassidy2000/math/blob/2985d59825416bd714452b5f32b8ac4bb4459c9b/05-knowledge/results/collatz_mediant_tree_K_20260930.md) suggested keeping the actual numeric distance separate from the rarity of the symbolic address.

These archive links explain the design choices, not reductions between the problems.
