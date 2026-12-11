# Exact lattice-erosion transport at every depth, including ghost rows and arbitrary structuring polygons

2026-12-11. This extends the disk transport of Gauss and Hadamard, and Euler's nonsymmetric smooth transport, to arbitrary convex shapes and all lattice erosions. It also gives a finite simultaneous residue decoder rather than treating the characters separately.

Let K be a compact convex subset of R², P the convex hull of a finite nonempty set of lattice vectors, and K'=K⊖P={z:z+P⊂K}. For a set S define its full horizontal row range J(S) to be all integers in its real vertical projection, **including empty lattice rows**. Write l(y)=ceil L(y), r(y)=floor U(y) for the left and right lattice endpoints (so empty lattice rows have l=r+1). Put m_x=|J(K)|−|J(K')|, and m_y the analogous loss in the column ranges. They are nonnegative because the row range of K' shifted by the integer height of any fixed vertex is contained in the row range of K.

## Monotone endpoint addresses

The eroded endpoints satisfy exactly

    l'(y) = max_(a,b) [l(y+b)−a],
    r'(y) = min_(a,b) [r(y+b)−a],

where (a,b) ranges over the vertices of P. Indeed all vertex conditions suffice by convexity of K and commute with rounding after the integer translations. For choice of extremizers use the unrounded real values first. In both streams one can pick b(y) nondecreasing as y increases: for convex L the difference L(y+b₂)−L(y+b₁) with b₂>b₁ is nondecreasing, so in a maximum choose the greatest b in ties. For concave U the difference is nonincreasing, so the same choice works for a minimum. With several vertices of the same height the best a per stream is independent of y. Hence each address stream y↦y+b(y) is injective and misses precisely m_x old addresses. It is a translation on each of at most #vertices(P) bands; the missed sets are bounded numbers of literal intervals. This requires neither nonempty lattice samples at the rows of K nor strict convexity nor small erosion depth. All endpoint expressions remain defined when K' is a line or point. If K' is empty both lists simply miss every address.

Let F_S(X,Y)=Σ_(u,v in S∩Z²)X^uY^v. Multiplying by 1−X expresses it as the difference of the endpoint streams Σ_y Y^y(X^l−X^(r+1)). A ghost row contributes identically zero, since l=r+1, so using these addresses is exact even for arbitrarily thin or rotated polygons. In the eroded stream, reindex by the old chosen row. Its monomial is the old endpoint monomial times X^(−a)Y^(−b), with the chosen vertex recorded. The two-sided count at X=Y=1 is retained by differentiating before specialization, or directly by summing r'−l'+1. More explicitly, letting G_L,G_U be the missed sets and a_L(y),a_U(y) the chosen vertex horizontal coordinates,

    |K∩Z²|−|K'∩Z²|
      = m_x + Σ_(z in G_U) r(z) − Σ_(z in G_L) l(z)
            + Σ_(y in J(K')) [a_U(y)−a_L(y)].

This generalizes the unsigned two-seam count to any convex lattice structuring element.

## Common-phase quotient and two-endpoint decoder

Let C be any finite quotient of Z² on which the vertices of P have a common class w. Equivalently the quotient kills all vertex differences. Let D be the full signed residue histogram of K' minus the histogram of K shifted by −w, and e_1,e_2 the classes of the standard lattice directions. In the group ring Z[C] the horizontal endpoint law gives (1−e_1)D = minus the shifted difference of missed endpoints (the right endpoints use r+1); the vertical version gives (1−e_2)D. The right sides have ℓ¹ norm at most 2m_x and 2m_y, respectively. These two data plus the total mass of D recover D uniquely: a vector killed by both differences is invariant under both generators, so is constant, and its total fixes that constant. The one-direction kernel consists of independent constants on that direction's orbits, so in general one direction alone would leave more than the total to determine. This is a simultaneous integral decoder, not a sum of approximate per-character readouts.

For a unitary character χ of Z² constant on the vertices with value χ(w), in any row direction e on which χ(e)≠1 we have

    |F_K'(χ)−χ(w)^(-1) F_K(χ)| ≤ 2m_e / |1−χ(e)|,

where m_e is the loss in integer ranges measured transverse to the row direction under a unimodular coordinate choice. The separate phase-weighted bands remain exact even when the vertices do not have a common phase.

For Manhattan erosion by integer k, the common-phase lattice quotient is Z²/⟨(2k,0),(k,−k)⟩ for k≥1; it has k² channels at phase +1 and k² at phase −1. This count includes the trivial channel (for that channel use the unsigned mass formula). In particular the checkerboard has phase (−1)^k, giving the sharp all-depth bound

    |Δ(K⊖kB₁)−(−1)^k Δ(K)| ≤ min(m_x,m_y).

If the real projection shrinks by exactly k at both ends in either coordinate, its m is 2k, as in the smooth small-depth result. No such width assumption is needed for the displayed inequality. A centered integer diamond of radius r at every 0≤k≤r has Δ_r=(−1)^r(2r+1), shows equality with 2k, and includes the degeneracy where the erosion is a point. The missing-address norm is the quantity to preserve on the lattice, not an assumption that all addressed rows have sites.
