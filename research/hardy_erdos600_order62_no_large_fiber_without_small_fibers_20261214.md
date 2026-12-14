# At order 62 large Schläfli fibers need small fibers to have any chance

On the 27-line base, allow **arbitrarily large** fibers but require every fiber to have size at least two and the total order to be 62. The exact pagewise cap-two maximum remains **648**. Combined with the [0-through-5 ceiling](https://github.com/eliottcassidy2000/math/blob/8b07e663acec996f91e4fa7482919419163f6558/research/hardy_erdos600_order62_zero_through_five_fiber_ceiling_20261214.md), a larger witness on this base has to use **both** a fiber of size zero or one and a fiber of size at least six. These are template constraints, not an unrestricted upper bound at order 62.

## Charge surplus copies quadratically

Put x=size−2≥0, so Σx=8. On each triangle keep P=12+2Σx+Σ_(pairs)xy, and the extra +1 for size pattern 233. The local mask satisfies the sharper upper
```
 local edges ≤ P + [233] − (1/5) Σ_(sites with x≥3) x(x−1)/2.
```
A page with a two-site fiber is covered by the [exact arbitrary-aspect rule](https://github.com/eliottcassidy2000/math/blob/b98cd6b5d900a2ddb2f08e1b23c7630b5434e743/research/hardy_erdos600_exact_two_site_fiber_cap_two_all_aspect_ratios_20261214.md). A page without one has all sizes ≥3 and sum ≤14. Beyond the earlier palette the only types are 336,337,338,346,347,356,446, with exact maxima 30,32,34,36,38,42,43. For these seven types the [rectangle replay](replay_hardy_erdos600_order62_large_fiber_local_bounds_20261214.js) keeps the two smaller fibers as the fixed core and exhausts the possible neighbor rectangles of the largest fiber. Its final loop verifies the displayed inequality on every allowed type.

Each vertex belongs to five pages. Thus the local charge pays precisely Σ_(x≥3)x(x−1)/2 at the global level. As in [the exact score reduction](https://github.com/eliottcassidy2000/math/blob/2f4d9a917e371bc2724cdbf237f679c91df7a5bf/research/hardy_erdos600_sharp_unequal_81_and_62_lift_ceiling_20261214.md), the graph spectrum bounds the quadratic adjacency score by floor(w²/6+w/2)+Σ_v x_v(x_v−1)/2 where w=8. After the charge cancellation the edge upper bound is 634+D+floor(f(z)), where D counts size-four fibers, z counts size-three fibers, and f(z)=z(z+3)/6; the last term bounds the 233-page bonus by the number of edges among size-three vertices. Since z≤8−2D, f(8)−f(z)≥D, and the bound is at most 648. The known two–three assignment attains it.
