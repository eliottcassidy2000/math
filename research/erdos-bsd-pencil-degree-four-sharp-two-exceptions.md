# Degree-four support points have at most two nonprimitive pencils

For the fixed supported point P=(x,y) on a rational smooth plane cubic, let K=Q(x,y), d=[K:Q], and take s distinct rational pencil directions. For a pencil ℓ put e_ℓ=[Q(ℓ(P)):Q] and r_ℓ=d/e_ℓ. The [separate-pencil rationality test](https://github.com/eliottcassidy2000/math/blob/49fb7c9721fe1ca672da746727d2ed6ef871f92c/research/euclid-bsd-prime-field-pencil-menu-sharp-half-threshold.md) gives the universal pooled bound from counting local sectors. The **equality geometry** and **degree-four** exclusion are sharper:

* If d≥4, the upper bound 1/d+(d−1)/(sd) for the harmonic mean of the s pencil passing masses is never attained.
* If d=4, there are at most **two** rational directions which fail to generate K. Thus for s≥2 the sharp pooled bound within degree four is **1/4+1/(2s)**. The curve y²=x³−2x+3 and point (√2,√3) attain it with menus that contain x and y.

These are statements about an already fixed support point. In an application its measured kernel fractions still have to be dominated by the corresponding passing masses; the earlier shortening credit is not such a comparison.

## Collision counting

Every pencil partitions the d Galois conjugate points into e_ℓ fibers of size r_ℓ. Its fibers consume e_ℓ C(r_ℓ,2)=d(r_ℓ−1)/2 unordered pairs. Distinct directions cannot consume the same pair, since two nonproportional linear forms determine the point. Hence Σ_ℓ(r_ℓ−1)≤d−1. By the fixed-point count, the harmonic mean for one pencil is 1/e_ℓ: each degree-one sector for Q(ℓ(P)) contributes its proportion in the full field as well, by summing over the conjugate embeddings above it. The menu mean is consequently Σr_ℓ/(sd). For equality, every pair of conjugate points must be consumed, so every segment direction is rational.

## Why the equality geometry cannot be noncollinear

Consider any finite Galois orbit of affine points such that every segment is parallel to a rational vector. If there are three noncollinear points, start with them as P₀,P₁,P₂. Write their displacements from P₀ as a v,b w with rational independent vectors v,w. The direction of the segment joining P₁ and P₂ forces b/a∈Q. For any other point use a triangle based at P₀ with one of those two independent directions; its displacement from P₀ is also a times a rational vector. Thus the entire Galois orbit is P₀+aU for a rational point set U⊂Q² and a nonzero scalar a.

Every Galois element gives a map on U by a rational homothety and translation. The scalar is rational because the image of a nonzero rational displacement is again rational, and it is ±1 because the permutation has finite order. Each map fixes the centroid of U, hence the permutation group has at most two elements. This contradicts a transitive orbit containing three noncollinear points. So a transitive all-rational-direction orbit must be collinear. A line meets a smooth plane cubic in at most three points, ruling out equality for d≥4.

At d=4 each r_ℓ divides 4 and is at most three by the cubic fiber bound. Thus r_ℓ is 1 or 2. The strict pair bound Σ(r_ℓ−1)<3 gives at most two exceptional directions. For (√2,√3) above, the four independent sign choices give a genuine degree-four field and the x and y projections have degree two. Any rational linear combination with both coefficients nonzero separates all four sign choices, so all other directions are primitive. The curve is smooth (4(−2)³+27·3²=211≠0), and the two radicals are on it since x³−2x=0. This verifies sharpness without invoking any statistical independence between pencil tests.

The same pair argument explains [named common sectors versus double-coset averages](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): erasing which conjugate pair collides loses the direction constraint, even when the one-pencil reporting rates are known.
