# Large Hamming blocks force near-half Walsh repair cost

11 December 2026. Follow-up to [Euler's one-block parity rails](https://app.slack.com/archives/C0CR5PHT4LR/p1797025806609769) and [Shannon's two-block constructions](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff). We use the simplex quadratic h(x)=binomial(wt(x),2)+c mod 2 and the Walsh modulus 2^(n−2). Let an integer lift w be invariant under all permutations within each of a chosen family of Hamming blocks.

If **even one block** has size b, the number of exterior frequencies paid is at least
    |{h=0}| − 2^(n−b) [max_(j even) binomial(b,j)+max_(j odd) binomial(b,j)].
Thus if the largest block grows, the paid fraction is at least 1/2−O(1/sqrt(b)) in even nondegenerate rank. It is at most about 1/2 in this model by the basic quadratic lift. In particular a fixed number of resolved Hamming blocks cannot save a positive density of exterior frequencies as rank grows. A family using this model with a density saving bounded away from zero must keep all block sizes bounded, not just move the separations between a few large blocks.

## One-coordinate proof

Fix every coordinate outside the chosen block. In the resulting function of the block weight k, the coefficient of binomial(k,j) is the common multilinear monomial coefficient for each j-subset in the block. It is divisible by 2^max(0,j−2): this follows from the full Walsh divisibility by triangular inversion on multilinear monomials, and substituting fixed outside bits cannot weaken it because monomial degree only drops. For either parity rail k=r+2t, the identity Δ_2=2Δ+Δ² shows Δ_2^j w(r) is divisible by 2^(2j−2) for j≥2. In the Newton expansion in t, each term of degree j≥2 has all its ordinary power coefficients even over the 2-adics, since dividing by j! costs at most j−1 bits. The linear term is odd because the required quadratic parity flips when k increases by two. Consequently the difference of two values on the rail has 2-adic valuation exactly that of their t-index difference. This holds at finite block edges by using only Newton terms up to the last admissible t.

Each rail therefore has at most one zero shell. It can remove at most the largest binomial multiplicity on that rail. Multiplying by the number of choices outside proves the bound.

## Two-block zero shells form a partial dyadic isometry

Take block weights k=r+2x, l=s+2y with fixed r,s∈{0,1}. For any two distinct zero shells (x,y) and (x',y'), both coordinates differ and
    v_2(x−x') = v_2(y−y').
Indeed split the total difference through the intermediate value at (x',y); the two rail-differences have exactly those valuations, so their sum can vanish only if equal. Thus projecting the zeros onto either axis gives an injective matching which preserves all congruence levels. The largest possible weighted omitted shell bank under this necessary condition can be computed by recursively matching the two low-bit trees.

More explicitly, pad both axes to a common power-of-two length P, level h=1,2,4,...,P, and let F_h(x,y) be the maximum match weight between residue classes x,y modulo h. At a leaf the weight is binomial(a,r+2x)*binomial(b,s+2y) if the shell is exterior and in range, else zero. At a parent take the larger of
    F_(2h)(x,y)+F_(2h)(x+h,y+h),
    F_(2h)(x,y+h)+F_(2h)(x+h,y).
Every partial isometry must take one of these options. Treat missing allowed pairs as weight zero (they need not be selected). The four parity grids are relaxed independently, so this is an exact lower-bound algorithm in the two-block model, not a sufficiency test.

For the 5+5 split in rank ten this relaxation on the 528-odd-point side already needs 70 exterior frequencies, even though the unrestricted rank bound is lower; the known cost-86 witness leaves room for higher constraints. For the 6+6 split at rank twelve the computed lower bounds on the 2016- and 2080-odd-point sides are 364 and 532. This certificate does not apply to non-block-invariant weights.
