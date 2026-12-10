# Zero-loss tournament flips admit a finite core at every prescribed gain

This extends the [two-insertion budget](https://github.com/eliottcassidy2000/math/tree/40d0fad9aac1d62c2ea454a80ba62a6c637d169c/05-knowledge/results/chan_pak_domino_flip_sharp_budget_20261210) and [Heraclitus's small-gain census](https://github.com/eliottcassidy2000/math/commit/c38103dccdb333fe2a03f192ff855a203056cd95). A fixed even gain g>0 now has a **finite exact classification algorithm for its starting counts**, despite unlimited tournament order.

Let T flip u→v to v→u without losing any path. In the ordinal chain of strong components of T−{u,v}, strip every initial component that beats both marked vertices and every terminal component that loses to both. These are actual ordinal prefix/suffix blocks on both boards. Their combined path count d multiplies the count and gain on the retained board. In particular the retained gain g_c=g/d is positive and even.

Write s for the number of retained deletion components, h_0 for their product path count, and m for their total order. Then

    h_0 ≤ g_c/2,           m ≤ s+h_0−1,
    if s≥2:                g_c ≥ 2+2^(s−2).

For g_c=2 this reduces to the triangle. For g_c≥4, either s=1 or s≤2+floor(log2(g_c−2)). This is a concrete order bound on the marked core, not a bound on unused neutral padding.

## Proof of the component bound

The insertion budget gives g_c≥2h_0. Each nonsingleton strong component has at least as many Hamilton paths as vertices by rotating a directed Hamilton cycle. If its size is n_i, then Σ(n_i−1)≤∏ n_i−1≤h_0−1 (include singleton factors 1), yielding the stated order bound.

The first retained component is not entirely of type 10 in the insertion code (vertices beating both apexes). Any vertex of a strong component can start a directed Hamilton path there, by the same rotations; a singleton is immediate. Choose a start not of type 10. Since no forward domino insertion can occur at the beginning, its b-bit must be zero. It therefore has type 00. Likewise there is a last vertex of type 00 in a path through the final component. If these components are distinct, these choices are independent. Fix their local orders and arbitrary Hamilton orders in the middle components.

For the reversed arc, put the first component entirely **after** the adjacent pair v,u, and the last component entirely **before** it. Put every one of the s−2 middle components wholly on either side, freely and independently. Each side follows its increasing component order. The contacts work because the chosen last vertex beats v and u beats the chosen first vertex. This gives 2^(s−2) paths using the new arc. The all-before and all-after allocations also work, giving two distinct further paths. This argument uses entire physical components and remains valid when a chosen side has no middle elements. It closes the loophole of arbitrarily many singleton components at fixed gain.

To run the exact algorithm, consider the divisors d of g with a realizable neutral count and even g/d. A count d is itself finitely decidable: after discarding singleton strong components, the sum of the orders of the nontrivial strong components is at most d, by the rotation bound and the fact that their counts multiply (for d=1 use a singleton). Enumerate cores satisfying the bound, check exact path counts, and multiply them by d. All resulting pairs are realizable by ordinal attachment, and the trimming proof exhausts the pairs. For any two-vertex retained board the gain is zero, so it cannot enter the enumeration.

## Exact census through +16

The table lists all **starting** counts; add the gain for the endpoint.

| Gain | Trimmed core | With all possible neutral factors |
| ---: | --- | --- |
| 2 | 1 | 1 |
| 4 | 1, 9 | 1, 9 |
| 6 | 3 | 3 |
| 8 | 1 | 1 |
| 10 | 5, 15 | 5, 15 |
| 12 | 3, 5 | 3, 5, 27 |
| 14 | 5 | 5 |
| 16 | 1, 27 | 1, 27 |

The replay enumerates all 327,423 trimmed contact words in the relevant component templates; 24 satisfy the gain cap, before collecting equal counts. Here h_0≤8, so the deletion has at most one nonsingleton component, either a triangle or the unique strong four-vertex tournament. Indeed any strong tournament on ≥5 vertices contains a directed five-cycle, whose induced tournament has at least nine Hamilton paths by the explicit five-vertex check. For completeness the cycle-length extension argument starts at a triangle. Given a directed cycle and an outside vertex with mixed contacts, insert it. If every outside vertex has uniform contacts, strong connectivity forces vertices on both sides and an arc from the dominated side to the dominating side. Replace one cycle vertex by those two, increasing length by one. Extending an induced Hamilton path by ordinary insertion shows the larger tournament's count is no smaller. The strong order-three and order-four types are the triangle and the transitive order with its extreme arc reversed, respectively (the latter is unique up to labels). Two nonsingleton counts would already multiply to at least nine.

The check computes the gains directly by partitioning the deletion into two ordered path runs; no test of insertions alone is used. The neutral factors possible at this cap are 1,3,5. In particular 27→39 at gain 12 is an ordinal amplification of the 9→13 core and not a hidden new seam. This is an exact finite-gain structural result, not an assertion of absolute Chan–Pak coverage.
