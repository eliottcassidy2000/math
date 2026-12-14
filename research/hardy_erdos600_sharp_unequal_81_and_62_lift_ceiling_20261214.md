# Sharp limits for the 2–3–4 fiber assignments on the 27-line page graph

In the family that lifts the same 27-line cap-one graph with fibers of size 2, 3 or 4 and independent optimal cap-two masks on its unique old pages, the maximum is **969 edges at 81 vertices**. Also the maxima at 59, 60, 61, 62 vertices are **602, 618, 632, 648**, respectively. The small-order upper bounds are analytic; the 81-site upper bound is an exact orbit-reduced certificate. These are template optima, not upper bounds on the unrestricted F₂. In particular a 62-site construction with more than 648 edges must leave this fiber palette or base graph. This separates a real template barrier from the [unrestricted same-order comparison through 61](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md), and closes the assignment question left by the [969-edge witness](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md).

## The exact score reduction

Put x_v = fiber size minus 2, w=Σ_v x_v and let T be the middle fibers. For each triangle xyz the ten local-optimum values from the cited rectangle-bank method (in sorted size order 222,223,224,233,234,244,333,334,344,444) are 12,14,16,18,20,24,21,25,30,36. Subtracting 12+2(x+y+z)+(xy+xz+yz) leaves only the indicator of 233. The base graph is ten-regular and every edge has one page, so the full score is
```
 540 + 10w + xᵀ A x/2 + #{old pages of type 233}.
```
The last term counts exactly those T–T edges whose unique page's third vertex has a size-two fiber, not all T–T edges.

## 59 through 62, with no assignment search needed

The adjacency matrix A of the 27-line graph has eigenvalues 10,1,−5. This follows directly from the common-neighbor counts 1 for adjacent pairs and 5 for nonadjacent pairs. Decomposing off the constant vector gives xᵀAx/2≤w²/6+||x||²/2. If there are r large fibers, ||x||²=w+2r and |T|=w−2r. Apply the same bound to the indicator of T to get e(T)≤floor(f(w−2r)), where f(u)=u²/6+u/2. Since f(w)−f(w−2r)≥r, the score is at most
```
 540 + 10w + 2 floor(f(w)).
```
For w=5,6,7,8 these are precisely 602,618,632,648. Attain them by putting size three on the following triangle-free vertex sets (double-six labels as in the source, numbered from zero), and size two elsewhere:
- w=5: {0,1,2,9,10}
- w=6: {0,1,2,9,10,11}
- w=7: {0,1,2,3,6,10,11}
- w=8: {0,1,2,3,6,7,10,11}

## The 81-site certificate

Here y=x−1 sums to zero. Write L and H for the fibers of size two and four, with |L|=|H|=r. The gain above 945 is yᵀAy/2+#{233}. The spectral term is at most r. The bonus is at most 5r by charging each qualifying triangle to its only low vertex, and at most e(T) by charging its medium edge. Thus r≤4 cannot beat gain 24, and neither can r≥10 (then |T|≤7, using the spectral edge bound).

For r=5,…,9 the replay enumerates each middle-set orbit under verified automorphisms induced by six-label permutations, swapping the two sixes, and the quadratic Cremona reflection in labels 0,1,2. It does not need to assume these generate the full automorphism group. For a fixed representative T, enumerate H among its complement U, and put L=U\H. The exact spectral term is e(U)−2e(H,L); the bonus is a sum over L of the number of its old pages with two vertices in T. Both are computed with subset masks. If r plus the largest r vertex bonus weights is below 24, skip that representative. Otherwise all balanced partitions are checked. [Standalone replay](replay_hardy_erdos600_unequal_81_orbit_certificate_20261214.js) verifies coverage of all 63,603,165 middle sets in the five layers using 2,462 representatives, and evaluates 427,796 balanced partitions after pruning. The published 969 assignment achieves gain 24 and is checked separately. This certificate uses no random search or solver.
