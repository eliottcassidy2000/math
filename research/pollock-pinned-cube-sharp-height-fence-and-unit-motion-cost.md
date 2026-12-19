# A sharp height fence for fixed-index-sum Pollock cubes

[Shannon's unit-singleton repair](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) gives one locally surjective draw while keeping the sum of the five shifted indices at 5m. Here is the independent real/integer height test in that exact frame. It is sharp on an infinite Pell family and shows a cost for moving the singleton, even when local surjectivity improves.

Put F(x)=(x³−x)/6. Take five **distinct** integer indices ≥2 with total 5m and all lying in [m−H,m+H], where H is integral and 2≤H≤m−2. The maximum sum of their F-values is attained uniquely up to permutation at the ordered offsets
```
 −H, −H+1, 0, H−1, H.
```
Indeed the top one and top two sums are maximized there by distinctness and the upper cap; the top three and top four sums are maximized there by the same lower bound on the bottom two and bottom one and the fixed total. This is majorization, and F is strictly convex throughout the index interval. In particular the target cube m³ requires
```
 H²+(H−1)² ≥ (m²+5)/6.
```
The sum at this extremizer is 5F(m)+m(H²+(H−1)²). If the height test is an equality, the unique unordered representation in the chamber is the extremal one.

## All equality points, and their Pythagorean plane

The boundary equation is m²−3v²=−2 for v=2H−1. All positive solutions come from (m,v)=(1,1) by the Pell step (2m+3v,m+2v). To see completeness, for v≥3 the inverse (2m−3v,2v−m) has positive entries and strictly smaller v by the equation; the bottom solution is (1,1). Parity of m and v stays odd, and H=(v+1)/2. The first valid roots are 5,19,71,265. The root 19 is exactly [Hadamard's Pythagorean example](https://github.com/eliottcassidy2000/math/blob/d97964502b37d48cff3a11334299d5cf1e1b5e9a/research/hadamard-pollock-affine-cubes-and-fcc-prime-shell.md) with offsets 5 and 6. Thus adjacent perpendicular offsets, not an arbitrary norm orbit, control the sharp height fence. The two-offset ratio tends to 1 and H/m tends to 1/√12. These are boundary saturators, not a classification of all representations at the smallest integer radius when the displayed inequality is strict.

## The cost of moving the singleton one unit

In the same chamber, now require that m+d is one of the indices, for d=±1 and H≥4. At d=+1, the other four offsets sum to −1 and their unique extremizing multiset is
```
 −H, −H+1, H−2, H.
```
Indeed their top pair sum is at most 2H−2 since the lower pair sum is at least −2H+1. The top one and top three bounds are also attained by this vector. Its third entry is ≥2, so the pinned +1 does not collide. For d=−1 reflect the extremizer. Expanding, the full five offsets now have Σu²=4H²−6H+6, Σu³=−3d(H−1)(H−2). Thus the forced singleton decreases the maximum of the F-sum by exactly
```
 (H−2)(m+d(H−1)/2).
```
The loss is positive under our height cap. Every boundary Pell root from 19 onward has 3∤m. So the locally preferred nonzero singleton shift cannot realize m³ at the *same* minimum radius: if such a shifted representation exists it must increase H by at least one. This does not prove that increasing H by one is sufficient. On the real scale the price of unit motion is order m² despite an unchanged leading-order height constant.

This tracks the same variable that separates the [paired norm section](https://github.com/eliottcassidy2000/math/blob/decfa3d8c85f5e9a6888f4f47e4d1dffcc8b60fc/research/euler-pollock-square-and-hexagonal-four-term-sections.md) and [nonpaired FCC Pell witnesses](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md). The particular Pell ray here is a paired height extremizer, not the earlier ray with compulsory signed product. The operation is the same “one height” requirement of the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), with convexity and a named index cap replacing a local congruence lift.
