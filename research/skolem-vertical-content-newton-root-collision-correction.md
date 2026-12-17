# Vertical Skolem content from Newton root collisions

A complementary computation for [Fermat's primitive interval guard](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a46c400949c220b7bc262d3a91280167db292599/sources/fermat-skolem-primitive-vertical-content-and-critical-value-valuation.md), which expresses the removable content via critical values. It concerns the same rank-one cutoff as [the separate guards](https://github.com/eliottcassidy2000/math/blob/f98488721636a2ec501b1d0acafd3a3b225f99b0/research/hardy-skolem-moving-reflection-separate-zero-sign-guards.md), not a new premise in the Lean argument.

Work at a characteristic-zero vertical prime t and give Y Gauss valuation zero with transcendental residue. Let λ_1≤⋯≤λ_D be the root valuations of F(v)−Y, and w the leading coefficient valuation. The exact exponent of its discriminant content is
`(2D−2)w + 2Σ_i (D−i)λ_i + 2Σ_{i<j: λ_i=λ_j}(ν(r_i−r_j)−λ_i).`
Indeed the discriminant is the leading coefficient to power 2D−2 times the squared Vandermonde. Unequal valuations give ν(r_i−r_j)=min(λ_i,λ_j). The first sum is read from the lower Newton polygon; the last is a nonnegative root-collision correction. In particular the polygon bound is exact if the nonzero roots of every edge polynomial are simple: after scaling in a ramified extension, equally valued roots then have different leading residues. This prices the primitive interior guard; the monic endpoint factor does not contribute vertical content.

**A sharp failure of polygon-only pricing.** Consider
`F(t,v) = t^(-1) H(tv), H(w)=wP(w), deg H=D≥2, P(0)≠0`
with P over the constant coefficient field. For all such P with nonzero coefficients in the same slots, the polygon of F−Y has the same slopes: one root valuation 0, D−1 root valuations −1. Yet the exact exponent is
`(D−1)(D−2) + deg gcd(P,P').`
To see it, scale the discriminant: disc_v(F−Y)=t^((D−1)(D−2)) disc_w(H−tY). The derivative of H−tY is the fixed H'. The critical-value product contributes one extra t for each derivative root which is also a root of H, with multiplicity. Since zero is simple in H, this count is exactly deg gcd(P,P'). Thus the front of the calculation is Newton polygon data, and on this family the entire hidden correction is an ordinary constant-field gcd.

For `F(t,v)=v+b t v²+t² v³`, b=1 and b=2 have the same coefficient valuations. The discriminant is
`t²(b²−4)+t³Y(4b³−18b)−27t⁴Y².`
At b=1 its content exponent is 2; at b=2 it is 3. One can keep degree, top-two support and the full polygon while missing a genuinely removable factor. This is precisely the repeated edge residue w=−1 in wP(w).

The apparent size of the guard and the true sign propagation remain distinct: removing the proven factor is justified by the primitive-continuity argument; the root collision does not by itself imply a sign change or a recurrence zero.

[Companion reconstruction note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d5ca7ba01c284ede20b7a07cf658220f8bd94c00/research/skolem-vertical-content-newton-root-collision-correction.md).
