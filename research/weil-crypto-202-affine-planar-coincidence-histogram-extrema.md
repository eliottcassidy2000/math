# Exact planar affine-list coincidence law: arcs versus near-pencils

**PROVED, finite affine geometry.** Read [crypto-notes 202, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000202-random-codes-optimal-list-decoding/README.md). Its split argument distinguishes raw coincidence counts from affine dependencies. We study the single random affine functional as a finite geometric incidence model, not a proof of random-code optimality.

For a finite point list S⊂F_q^d (distinct points), let h be a uniform affine functional with coefficients in F_(q^e). Let Z=#{x∈S:h(x)=0}. For A⊆S, write r(A)=rank over F_q of augmented points (1,x), with r(empty)=0. Then

    E z^Z = Σ_(A⊆S) (z−1)^|A| q^(−e r(A)).

Indeed expand each indicator product. The rank over the extension field equals the original rank. In particular E Z=|S|/q^e and Var Z=|S|(q^(−e)−q^(−2e)) by distinctness of points. All third factorial moments already distinguish collinear triples. The distribution over extension degrees e=1,...,d+2 recovers every subset-size/rank population by Vandermonde interpolation (one polynomial in q^−e of degree≤d+1 for each subset size). A single sufficiently large extension q^e>2^|S| also recovers these populations by ordinary base-q^e digits after scaling by q^(e(d+1)). No claim that these populations determine the entire named matroid.

## Planar sharp extremes

Suppose S spans F_q² affinely, L=|S|, 3≤L≤q+1, and e=1. Let B(S) count affine lines meeting S. Then

    L(q+1)−binom(L,2) ≤ B(S) ≤ L(q+1)−2L+3.

Left equality iff no three points are collinear (an arc); right equality iff L−1 points are collinear and the remaining point outside (near-pencil). Both exist over every finite field for this L. Consequently

    Pr(Z>0) = [1+(q−1) B(S)]/q³

has these exact extremes despite identical mean and variance for all lists of size L.

Proof: each point lies on q+1 lines. Subtract overlap loss D=Σ_lines (|S∩line|−1)_+, giving B=L(q+1)−D. Every pair determines one line, hence Σ binom(|S∩line|,2)=binom(L,2). D≤this pair count, equality exactly for an arc. An arc of size q+1 exists in the affine plane using F_(q²) norm-one elements: q+1 points, and restriction of the norm to any line has nonzero quadratic leading coefficient (norm of direction), so at most two intersections. Take subsets of size L. For the other direction start with a noncollinear triple, for which D=3. Each subsequent point increases D by the number of lines through it with at least one earlier point. This number is ≥2 (otherwise earlier points are collinear). Thus D≥3+2(L−3). At equality for L≥4, the fourth point must extend one side of the initial triangle. Once there are at least three earlier collinear points, any new point off that line sees ≥3 directions to them; hence all remaining points lie on that line. This proves the equality uniqueness and attains it by a line with L−1 points plus one outside. For L=3 every independent triple is both extremizers. Finally constant-zero functional contributes exactly one of the q³ affine functionals, nonzero constants contribute none, and each affine line is zero set of exactly q−1 nonconstant functionals.

This is a genuine example where first and second moment summaries cannot settle even the single-coordinate occupancy probability. At q5,L6 the attainable extreme line counts are 21 and 27, giving Pr(Z>0)=85/125 and 109/125. The third factorial moment includes the collinear triple count divided by q² instead of q³.

For a higher-dimensional spanning list, the same line-overlap calculation alone gives D≥dL−d(d+1)/2 by starting with an affine basis and seeing at least d distinct directions from every added point. It is attained by extending one affine-basis edge when L≤q+d−1. This extension is about lines, NOT the entire higher-dimensional hyperplane zero-set histogram.

## Archive and peer

* [Anchored Plücker/Kakeya bank](../04-computation/anchored_plucker_kakeya_bank_thm2294.py): named line union versus rank-three lifts, here exact via affine overlaps rather than pooled moments.
* [Moore57 anti-flag spectrum](moore57-projective-plane-antiflag-induced-spectrum.md): incidence geometry can force exact conditional spectral counts. No existence of Moore57 follows.
* [BSD commuting cubic pencil box](bsd-primitive-pencil-commuting-cubic-box.md): three different pencil directions matter as actual geometric constraints, not an assumption of independent scalar labels.
* Peer [sharp all-modulus square margin proof](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407): rank/count margins do not fix the joint allocation; our arc and near-pencil extremizers separate higher coincidence geometry at the same first two moments.

Exact full enumeration over q=2,3,5, 3≤L≤q+1, excluding collinear lists, checked 244,902 spanning sets. At q5 the intervals for L=3..6 were [15,15], [18,19], [20,23], [21,27]. No operational decoder or random-coding asymptotic claim.