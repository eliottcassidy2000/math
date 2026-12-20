# The fifth equal-turn ramp has an exact local prefix cutoff

The [full fifth same-turn obstruction](https://github.com/eliottcassidy2000/math/blob/6aadd901ea83922d3cafb4779658c39dbd20527b/research/euler-gilbreath-fifth-traversal-impossible-mod-five.md) leaves partial fifth traversals open. For an odd turn J≥7, every inert prime q dividing 2J−3 gives an explicit cutoff for those prefixes. This refines the [odd-turn collision](https://github.com/eliottcassidy2000/math/blob/f37b004add832a94dcc5422c132bf14cec41680d/research/littlewood-gilbreath-five-equal-traversals-inert-collision.md); cutoffs here are exact at the named prime, not necessarily on the whole wheel.

Continue the same equal-turn word with cap H and q≡3 mod 4 dividing 2J−3. In the coordinate z=8(offset−H)+1, the first four saturated square images have discriminants z,20−z,z−10,30−z. They are saturated because q≤2J−3 and each index range contains a representative of every triangular value. The separate origin is z=1−8H. Let M_q be the phases where all four discriminants are nonzero nonsquares, omitting that origin. If M_q is empty, even the first four traversals fail at q.

Otherwise the fifth arm has discriminant z−20. For each z in M_q, this is a nonzero square because 20−z is a nonsquare and −1 is a nonsquare. The two square roots leave a unique odd representative y in [1,q−2]. The first index of the fifth arm that closes that phase is i=(y−1)/2 in the triangular list (2i+1)². The case y=1 would give z=21, already filled by the fourth discriminant 9. The final point already present after four arms corresponds to fifth index i=1; appending k new gaps extends the index to k+1. Thus, writing y_z=q−2d_z and d*=min_{z in M_q} d_z, the exact threshold in the index i, after which no phase remains, is
```
R_q = (q−1)/2 − d*.
```
In particular at most R_q−2 new fifth gaps can pass this prime, and globally one takes the minimum such bound across inert factors. The proof retains the same phase on all arms; it does not sum their separate survivor counts. It also covers the exceptional large factor q=2J−3 without assuming a completed fifth arm.

## Four lost early options on the negative-Pell branch

If u²−2J²=−1, the [four-traversal Pell family](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md), then 14 is square modulo q: (2u)²=14 when 2J=3 modulo q. The candidate z=20+4d² cannot work for d=1,2,3,4:
- d=1: z−10=14 is square.
- d=2: z=36 is square.
- d=3: z=56=4·14 is square.
- d=4: z=84=14·6 and 30−z=−54=−9·6 have opposite square characters.

A surviving four-arm Pell cap therefore allows at most **(q−15)/2** new fifth gaps at every inert divisor q of 2J−3. When q=31 and the origin is not the final surviving phase, d*=5 and that local bound is attained: eight new gaps leave a phase and the ninth closes the wheel. For comparison the first usable d at q=43,47,67 is 8,9,5 before the separate origin test. These can be verified by the four discriminants at z=20+4d². None of the bounds is a statement about unequal turns, the whole wheel being attained, or actual prime sequences.
