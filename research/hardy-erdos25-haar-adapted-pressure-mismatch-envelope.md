# Erdős #25: a Haar-tail sharp envelope for witness-count mismatch

Extend [Erdős's monotone joint-law half-pressure reduction](https://github.com/eliottcassidy2000/math/blob/42df66298cfbcc5988a32449980ea621f4235629/research/erdos25-single-thinning-annealed-joint-multiplicity-rigidity.md). His quantitative transport bounds compare different thinning probabilities using only the total cylinder mass. The law of actual Haar witness counts gives a finer exact envelope for how many **integers can have the wrong limiting multiplicity**, not only an excess hit curve. This is unconditional for every subsequential ordered limit; sharpness of the envelope is for abstract ordered couplings, not claimed for arithmetic realizations.

Let ν be any subsequential joint harmonic limit of (x,V), with marginal μ on the profinite address and V≥W(x), where W is the undelayed Haar multiplicity. Let B be a fixed cylinder and 0<p<1. Put a=1−p, and
    δ = ∫_B (a^W−a^V) dν,
    m_j = μ(B ∩ {W=j}),  j≥0,
    u = ν(B ∩ {W<V}).
Here W=∞ forces V=∞ and contributes zero to both quantities.

**The sharp cost-constrained upper envelope** for u among ordered couplings with this fixed Haar marginal and pressure loss at most δ is
    F_B(δ) = inf_(λ≥0) [ λδ + Σ_(j≥0) m_j (1−λ p a^j)_+ ].
Equivalently fill the finite Haar count layers from largest count downwards, buying mass at price p a^j per unit, with at most one partially purchased count layer. The pressure price is exact for increasing W by one; paying for any larger increase can only reduce the maximum possible mass at a fixed budget.

## Proof

Write u_j=ν(B,W=j,V>j). Then 0≤u_j≤m_j and
    δ ≥ Σ p a^j u_j,
because a^j−a^V≥p a^j whenever V>j. For any λ≥0,
    Σ u_j ≤ λδ + Σ m_j(1−λ p a^j)_+.
Equality of the optimum with the infimum follows from the usual one-constraint fractional allocation (or directly compare gain/price, which increases strictly with j). The tail sums of the prices tend to zero. If δ lies between the price of all layers above j and the price including layer j, choose all higher layers and the requisite fractional mass in j. If δ is at least the price of all finite layers, purchase them all. Splitting each chosen Haar layer into the required mass is always possible because the profinite Haar marginal is nonatomic; alternatively use a randomized conditional coupling. On selected points set V=W+1, on the others V=W. This attains the upper envelope under the prescribed budget. It does not assert the equality coupling arises from delayed arithmetic rows.

A simple usable bound, for any finite k≥0, is
    u ≤ δ/(p a^k) + μ(B ∩ {k<W<∞}).
The high-count tail is *finite counts only*, not the Haar mass with W=∞. In particular if the finite tail decays exponentially, μ(B∩{k<W<∞})≤C e^(−ck), then u=O_{p,C,c}(δ^(c/(c+|log a|))) by balancing the two terms. With only a finite first moment on finite counts, the corresponding bound is O(1/log(1/δ)) as δ↓0. The sharp envelope often gives a better value than either generic rate.

## Exact transport and the residual total-variation barrier

On the observed compact pressure coordinate y=a^V, the natural same-address coupling has mean absolute displacement δ on B. Every coupling of those same two conditional scalar laws has mean |y−y'| at least the absolute difference of their means, namely δ/μ(B) after normalization. The ordered joint limit therefore realizes exactly the optimal 1-Wasserstein distance on the soft coordinate, with no loss from keeping the address.

Suppose one interior pressure identity holds and thus Erdős's entire graph-law convergence follows. Fix any modulus M and view (n mod M,V(n)) as a **countable** observation law on (Z/M)×(N_0∪{∞}). Each finite cell converges to its Haar counterpart, but V(n) is always finite. Consequently the exact limiting total-variation distance is μ(W=∞). Proof: the infinite cells give this lower bound on every cutoff. Conversely total variation is one minus the sum of the overlaps min(empirical cell mass, Haar cell mass). Fatou on the finite cells shows liminf overlap at least the Haar finite-count mass 1−μ(W=∞), giving the matching upper bound. This says nothing about TV of the full profinite-address law, where the empirical marginal is atomic. It identifies exactly when a finite address register plus the uncapped multiplicity converges in TV. For a capped count min(V,k) there are finitely many cells and TV always tends to zero under the pressure identity.

Together these show why pressure can metrize a richer law without forcing uniform recovery of the infinite-multiplicity boundary. The new envelope uses the *actual* Haar tail, so one can localize the residual uncertainty on suitable cylinders even in systems with positive infinite-count mass elsewhere.

## Three archived mechanisms
- [Frobenius adjacent twist convex entropy](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/05-knowledge/results/weil_frobenius_adjacent_twist_convex_entropy.md): motivates transporting mass in the actual monotone coordinate, rather than comparing only the number of displaced atoms.
- [Mod-15 folded count entropy tariff](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/research/weil-gilbreath-mod15-folded-counts-entropy-phase.md): separates a fixed pressure price from the number of higher-multiplicity exceptions it can hide.
- [Nim-39 fraction dynamics edit tail](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/05-knowledge/results/nim39_fraction_dynamics_20261210/EDIT-TAIL.md): motivates compactifying infinite multiplicity separately from finite marked fibers.

No proof that δ=0 in general and no counterexample to Erdős #25 is supplied.
