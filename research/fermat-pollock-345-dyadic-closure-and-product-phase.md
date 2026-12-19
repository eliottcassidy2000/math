# Dyadic closure and the hidden product phase of 3–4–5 rotations

This is the dyadic companion to [Riemann's ternary closure](https://github.com/eliottcassidy2000/math/blob/40f75534f10f2811a381c25fc9a73590f74554db/research/riemann-pollock-345-rotations-full-ternary-closure.md), using the [even-coordinate condition in the full pinned FCC chart](https://github.com/eliottcassidy2000/math/blob/3d9467d39d3468f8e7d4a23a2ee3164f8c50eea8/research/fermat-pollock-pinned-cubes-exact-dyadic-ternary-strata.md). It is a statement about a group of localized rotations, not integral or positive Pollock orbits.

Use three named plane rotations with blocks R=((3,−4),(4,3))/5. Let G be their generated subgroup in SO(3,Z₂). The closure of G is exactly the inverse image of an eight-element subgroup modulo 8. Therefore its image modulo 2^k has size 8^(k−2) for k≥3. Here the inverse image is inside SO(3,Z₂), not inside the potentially larger set of matrices passing a truncated orthogonality congruence.

## Matrix proof

Modulo 8, each named generator has diagonal −1 on its plane and 1 elsewhere, and off-diagonal 4 on the two entries of that plane. These are commuting involutions: multiplying 4 by either diagonal sign has the same result, and any product of two 4s is zero at this precision. Their three separate off-diagonal entries are independent. Thus the low subgroup has exactly 8 elements.

In each plane R² has cosine −7/25 and sine 24/25. It is I+8J modulo 16, where J is the elementary skew matrix of that plane; the real part differs from 1 by −32/25. By repeated squaring, R^(2^(j−2)) is I+2^j J modulo 2^(j+1) for every j≥3. If an actual dyadic orthogonal matrix is I+2^j A, orthogonality gives symmetric A mod 2, and the squared norm of each column gives 2A_ii=−2^j sum_l A_li² in Z₂. Hence A_ii is even. The three elementary skew matrices span exactly the allowed first corrections, and all are attained. Strip successive digits using these plane powers. This proves density in the full level-eight congruence subgroup and proves the inverse image assertion. Direct matrix BFS gives 8,64,512,4096 at moduli 8,16,32,64.

## The complete named endpoint phase

For primitive integral dyadic vectors of equal squared norm, alignment modulo 8 under the eight-element group is enough for alignment to every higher dyadic precision. Indeed after matching to precision 2^j, write the remaining error as 2^j e. The norm identity gives v·e=0 modulo 2. Choose z with z·v=1; then e z^T+z e^T is alternating modulo 2 and sends v to e. Lift its three coefficients with the matrix step above. For a finite precision 2^k, it is enough that norms agree modulo 2^(k+1), which is well defined independent of representatives.

Now keep the same named 8-divisible coordinate w at both endpoints and take u,v odd. A single mixed-plane generator sends w from 0 to 4 modulo 8. Thus among the eight low group elements exactly those using both mixed planes or neither can end back on the pinned sheet. The four endpoint pairs are

    (u,v), (−u,−v), (4−u,4−v), (u+4,v+4)   mod 8.

They are distinct for odd u,v and all preserve uv modulo 8. There are four ordered odd pairs for any prescribed product modulo 8, so uv modulo 8 is the exact phase. For example (1,7,8) and (5,5,8) have equal squared norm 114 and the same named even coordinate, but products 7 and 1. No chain of the three generators connects those endpoints, even with dyadic precision only and no positivity condition.

If arbitrary determinant-one signed coordinate permutations are added as moves, this extra phase disappears: by flipping the signs of an odd coordinate and the even one one can replace uv by −uv. Equal squared norm fixes (uv)² mod 16 because each odd square is 1 or 9 mod 16, while w² is zero there. That determines uv up to sign modulo 8. The permitted signed permutations can also align the named even slot if it was not fixed. Thus on the pinned type the enlarged dyadic closure has no additional endpoint obstruction on a fixed-norm fiber. This last claim is for the enlarged group, not the rotation-only graph. Neither one controls the coincidence-subspace conditions modulo 5 at each integer step or the positive-height fence.
