# When a head-wise affine return preserves the marked Witt Newton code

This answers the *finite* part of the [mixed-digit Newton erasure bank question](https://github.com/eliottcassidy2000/math/blob/d361693dfc9e906ea9ed190e3315dfdea7f6ad3f/research/witt_mixed_digit_newton_tensor_and_inverse_erasure_20261215.md). The [source crosswalk for M44118](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7fcde7b29581741d99c8603bd623b1bf6357843e/sources/hardy_project11_higher_witt_coordinates_and_sharp_unit_return_20261215.md) gives a genuine translation on Witt variables at fixed p. That is not yet a return on a named row of the separate X-table selected by [M67108 and M56765](https://github.com/eliottcassidy2000/math/blob/7b0d51e1b06e9cb8048c9d04199259c364b26f09/research/project11_preliminary_prime_scope_and_shrink_margin_20261215.md).

## The exact finite test

Take a Cartesian grid H×E of distinct field points, H the head alphabet with q points. The first d=tq+r mixed-radix Newton lanes, 0≤r<q, span the evaluations of
```
Σ_(j<t) f_j(x)y^j + f_t(x)y^t,
```
where the lower f_j are arbitrary functions on H, and f_t evaluates a polynomial of degree <r there (zero if r=0). Assume d≤q|E|; all included y degrees are then <|E|. The finite model selects known named sites, not just a row count.

Consider a bijection of this grid of the form (x,y)↦(π(x),α(x)y+β(x)), with π a head permutation and each fiber map a bijection E→E. It preserves the evaluation code exactly iff
```
f(x) ↦ α(x)^t f(π(x))
```
preserves the degree-<r head code. Indeed all lower y-degrees are already unrestricted; the leading y^t coefficient transforms by the displayed rule, without any reduction because y-degree is unchanged and below the grid size. The lower-degree subspace is preserved automatically. Invariance of the top coefficient subspace is both necessary and sufficient and dimension ensures equality. Consequently, when an integer number of full head layers is kept (r=0), **every** such fiber-affine return preserves the whole erasure hierarchy. This includes the six-lane F_3×F_9 example. For an incomplete final layer, fiberwise affineness alone can fail.

For H=F_q and r=2<q, the rule is particularly rigid: π must be affine over F_q and α(x)^t must be constant. Indeed the transformed basis 1,x gives affine functions A+Bx=α(x)^t and C+Dx=α(x)^tπ(x), with nonzero determinant because the transformation is injective. Hence π comes from a fractional linear map over the ambient field permuting F_q. Choose three distinct head points. The unique fractional linear map taking them to their images is defined over F_q (three-point normalization), so the given map has a denominator with no zero in F_q only if that denominator is constant. This gives an affine π and forces B=0. Conversely these conditions suffice. For example over F_5, swapping head points 1 and 2, fixing the other three, and leaving y alone is fiber-affine but destroys the top two-dimensional head lane. An exhaustive check of 5!·4^5=122,880 permutation and nonzero multiplier choices over F_5 confirms this criterion; exactly 80 pass.

## What the actual Witt translation contributes

For a fixed addend (a_0,a_1) in length-two Witt coordinates, its head map is x→x+a_0 and its second-coordinate map is
```
y → y + a_1 + (x^p+a_0^p−(x+a_0)^p)/p   mod p,
```
where the quotient means the integral polynomial, then reduced. Thus an actual Witt translation on a preserved full mixed grid has α=1 and an affine head map. The carry term may vary with the head, but the exact test shows it does not force re-pricing the Newton erasure bank. This is stronger than preserving only the address histogram. It is narrower than saying the selector provides such a grid: M44118 proves composition of polynomial translations at the same prime, whereas [M67108:69–76](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L69-L76) fixes a residue-valued X-table before varying compatible input lifts. Those types and quantifiers do not identify its row addresses with the Witt digits, let alone certify that the actual marked selector changes head classes affinely. A usable source lift still needs an identified row, its occupied fibers, and the comparison's actual operation on them.

The [fixed-section carry](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md) can be nonzero despite this code invariance: preservation of a family of read functions doesn't produce a carry-free section. The [selector-staircase erasure theorem](https://github.com/eliottcassidy2000/math/blob/5d35a4fa1c80e9229e68ddea4a01a401c5d81406/research/project11_digit_lower_selector_slices_exact_joint_erasure_ranks_20261215.md) concerns a named evaluation space; the criterion says exactly when this particular family of moving charts carries that space rather than just its size.
