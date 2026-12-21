# Split ternary T=4: the swap first appears at rung eight

The [split-ternary calculation](https://github.com/eliottcassidy2000/math/blob/a2683817abf4af7edd4165dbbf7e8f189874c23c/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md#two-more-split-heights-t3-and-t4) gives rung six as J × F₄ × B₄, with centerless directly indecomposable nonisomorphic companions F₄ and B₄ and Aut(B₄)=F₄ complete. Thus (seed = 0)
```
6: J × F₄ × B₄
7: J × F₄²
8: J × (F₄² ⋊ C₂).
```
At six J separates by its nonabelian socle; the other two factors cannot swap since they are nonisomorphic. Automorphisms of this centerless product are exactly the product of the factor automorphism groups. Only after that step are the two equal factors present. The swap is outer on rung seven, because inner conjugation preserves each direct factor.

At eight the wreath's perfect residual is its base F₄², since F₄ is perfect. The base is characteristic and its centralizer is trivial (the faithful swap prevents a swapping element from centralizing it, and the base has trivial center). Restriction injects Aut of the wreath into Aut(F₄²), precisely F₄²⋊C₂, already attained by the inner group. The wreath has no nonabelian minimal normal subgroup: it has a faithful elementary abelian translation layer, and any nonabelian minimal normal subgroup would centralize that layer, whose centralizer is the layer itself. Thus J again separates by its nonabelian socle and remains complete. This note only calculates T=4. In the [later full table](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md), T=3 also needs its own separate central-bank step, giving 5,5,7,8 for T=1,2,3,4.

This is the same [last-block delay as the e=2 bank](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md): ordinary Aut sees the source factors, not their successors.
