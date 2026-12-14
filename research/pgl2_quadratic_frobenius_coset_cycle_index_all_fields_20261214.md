# Quadratic Frobenius cycle index in every finite characteristic

The [even-field calculation](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) extends to odd q. In the quadratic Frobenius coset of G=PGL₂(F_(q²)), it is the order d of the *square* that matters. Write p=char(F_q). Use these cycle patterns and weights; each class weight is its fraction of Gσ.

- Pure σ: 1^(q+1) 2^((q²−q)/2), weight 1/[q(q²−1)].
- Unipotent square: weight 1/q. At odd p the shape is 1 p^(q/p) (2p)^((q²−q)/(2p)); at p=2 it is 1 4^(q²/4).
- Split square: one class per inverse pair of nonidentity α∈F_q*, d=ord(α). Weight 1/(q−1), except the self-inverse d=2 case has weight 1/[2(q−1)]. At odd d the pattern is 1² d^((q−1)/d) (2d)^((q²−q)/(2d)). At even d it is 1² (2d)^((q²−1)/(2d)).
- Nonsplit square: one class per inverse pair of nonidentity α in the norm-one group of F_(q²)*, d=ord(α). Weight 1/(q+1), except d=2 has weight 1/[2(q+1)]. At odd d the pattern is 2 d^((q+1)/d) (2d)^((q²−q−2)/(2d)). At even d it is 2 (2d)^((q²−1)/(2d)).

For each shape multiply (1+t^j) over its cycles of length j; take the weighted sum. Its degree-s coefficient counts exactly the projective s-subset classes stable under quadratic Frobenius.

## Mock up the norm, not a square root in the smaller field

For a split square take T(x)=c x^q in the standard coordinate, with c^(q+1)=α. For a nonsplit square use a coordinate where σ is x↦1/x^q, obtained as (x−u)/(x−u^q) for any u outside the smaller field. Here T(x)=c/x^q, with c^(1−q)=α. Both choices are possible by cyclicity of the finite multiplicative group. In either coordinate T² multiplies by α, while T acts on its two eigenpoints as respectively identity or exchange. For distinct inverse pairs the squares are not conjugate; the two order-two types are likewise distinct because of the T-action on the eigenpoints.

Away from the eigenpoints T² has constant period d. If d is even, T thus has period 2d. For d odd the candidates are d and 2d, with the first exactly at the fixed points of T^d. The latter is a semilinear involution: in the split coordinate its multiplier has norm one, so scalar conjugacy identifies it with x↦x^q and there are q+1 fixed points, two eigenpoints included. In the nonsplit coordinate it is x↦b/x^q for b∈F_q*, so the fixed points solve x^(q+1)=b, giving q+1 points none of which are eigenpoints. This proves the patterns.

For the centralizers, a commuting projectivity must preserve the eigenpair of T². The diagonal maps in this coordinate that commute with T number q−1 (split) or q+1 (nonsplit). To swap eigenpoints a commuting map must be x↦h/x; the condition becomes h^(q−1)=c^(−2) in the split case or h^(q+1)=c² in the nonsplit case. The first is soluble exactly if the right-hand side has norm 1, the second exactly if it lies in F_q*. Both conditions are equivalent to α²=1. This proves the factor of two, rather than miscounting that class using its rotation order alone.

For an odd-characteristic unipotent square take T(x)=x^q+1/2. Then T² translates by 1 and T^p=σ. Its only point of period 1 is infinity; the other q finite rational points have period p and the rest have period 2p. Centralizing the translation again forces a translation, and commuting with T forces its parameter to lie in F_q. The even unipotent and pure involution cases were already proved. The four row-weights still sum to 1 because the d=2 inverse singleton has half the usual weight; the summed torus weights are (q−2)/[2(q−1)] and q/[2(q+1)]. So these distinct classes exhaust the coset.

Example q=3, where |G|=720: the coset census is 30 of (1^4 2^3), 240 of (1 3 6), 180 of (1² 4²), 90 of (2 4²), and 180 of (2 8). Thus the two order-two squares have equal rotation order on non-eigenpoints but different eigenpoint records.

## Exact first moved size in odd square fields

For odd q let R count the roots in F_q of x²−x+1: it is 1 in characteristic 3, 2 for q≡1 mod 3, and 0 for q≡2 mod 3. Quadratic Frobenius exchanges exactly

    [q²−4q+7−2·1_(p=3)−2R]/12

pairs of four-point projective classes. To see this, take the six cross-ratio transformations on F_(q²) minus 0 and 1. The ordinary Burnside numerator is (q²−2)+3+2(2−1_(p=3)): each involution fixes one point and each order-three transformation fixes the roots of x²−x+1. The twisted numerator is (q−2)+3q+2R. For a transposition, choose x↦1−x as representative, giving the q solutions of x+x^q=1, none excluded. For an order-three transformation h, any point fixed by hσ is fixed by h² and thus by h, reducing the twisted test to those roots in F_q. Subtract the two orbit counts and halve. It follows that for q≥5 odd a four-point class already moves, and no smaller class can move by triple transitivity.

At q=3 no subset class moves at any size. The ordinary cycle census on the 10 points, sorted by type, is 1 identity, 80 of (1 3³), 45 of (1² 2⁴), 90 of (1² 4²), 180 of (1² 8), 36 of (2⁵), 144 of (5²), and 144 of (10). These follow from the unipotent and two-torus centralizer counts in PGL₂(F₉), with inversion doubling the centralizer at order two. Expanding the ordinary and twisted cycle sums gives the same coefficient vector (1,1,1,1,2,2,2,1,1,1,1). Direct coset permutation checks also reproduced the cycle type formulas at q=3 and q=5. Together with the independent even-field result of [Weil](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md), the delay at F₁₆ is therefore exceptional in every characteristic.
