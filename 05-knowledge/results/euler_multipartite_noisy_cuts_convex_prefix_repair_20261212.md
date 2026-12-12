# Noisy degree cuts can be repaired before the moment inversion

This extends [the exact-cut sharp Hölder estimate](https://github.com/eliottcassidy2000/math/commit/e77932d64b4f4f3b2a5bc9d0e0cb42917d56b535) (also [Hadamard's independent quantitative proof](https://github.com/eliottcassidy2000/math/commit/dca4ee74b225774cef1ac08064fea9b101d4d6bf)). The marked degree cuts and the retained moments may now both be noisy. The repair is a convex envelope on prefix sums, not a translation applied to each block separately.

Let a,b be two nondecreasing k-lists in [0,1], with marked prefix lengths r₁,…,r_h. Include 0 and k among the marked lengths, so the total is another mark. At all these positions suppose the prefix-sum discrepancy is at most δ. Let ε be the maximum error in their power sums of degrees 2 through q=k−h. For q≥2,

    ||a−b||_∞ ≤ D + (16k)^((q−1)/q) (ε+q k D)^(1/q),
    D = (2k+2)δ.

For q=1 the bound is D by itself. The exponent 1/q remains sharp uniformly, since exact cuts are included. If the raw readings are degree sums instead of lower prefix sums, propagate the total-mass error using the identity degree sum = r·total − prefix.

## Construct an admissible intermediate list

Let A,B be the piecewise linear interpolations of the integer prefix sums of a,b on [0,k]. These are convex, nondecreasing and 1-Lipschitz. Interpolate the *marked* values of A to form a convex polygonal function U, likewise with slopes in [0,1]. At a marked point j, the adjacent chord slopes for A differ by at most 2δ from the corresponding chord slopes for B (interval lengths are at least one). The left B chord slope is at most the left derivative b_j of B at j; the right B chord slope is at least its right derivative b_(j+1). Thus the allowed supporting-slope interval for U at j lies within distance 2δ of the supporting-slope interval for B at j, in the sense that one can choose p_j for U and q_j for B with |p_j−q_j|≤2δ. At j=0 the intervals are [0,U'(0+)] and [0,B'(0+)], and at k they are [U'(k−),1] and [B'(k−),1]; the choices also work there.

Define the affine line L_j(x)=A(j)+p_j(x−j). It supports U globally and hits the mark exactly. Since B(j)+q_j(x−j) is a supporting line for B,

    L_j(x) ≤ B(x)+δ+2kδ.

Take C(x)=max(B(x)−δ, max_j L_j(x)). The maximum preserves convexity, monotonicity and the 1-Lipschitz bound. At every marked j it equals A(j): its own supporting line attains that value, no other line exceeds the convex U there, and B(j)−δ≤A(j). Thus c_i=C(i)−C(i−1) is a nondecreasing list in [0,1] that matches all the marks of a exactly.

Pointwise B−δ≤C≤B+(2k+1)δ, hence ||c−b||_∞≤(2k+2)δ. A power sum of degree m changes by at most m k D between b and c, by the mean-value bound on [0,1]. Applying the exact-cut moment theorem to a and c, then using the triangle inequality, proves the claim.

Rigidly shifting blocks would not work. For instance b=(0,1/2 | 1/2,1) and a=(η,1/2 | 1/2,1−η) for 0<η<1/2 have valid but different block sums. Translating the left block by +η/2 and the right by −η/2 breaks sortedness at the cut. The supporting-line repair keeps one common sorted frame without assuming separated blocks.
