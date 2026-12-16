# Odd distances on the low-aperture Collatz frontier: exact from trees

The [thirteen-step fractional frontier](https://github.com/eliottcassidy2000/math/blob/c0f070b7bbeb4acbd773c296e20f15f2b1e5e860/research/collatz-widened-absolute-code-thirteen-step-aperture-frontier.md) has an integer effect invisible on the distance-8h progression. In the first eight aperture phases of the widened 30-wrap absolute-incidence model, the exact cell counts at **every integer distance** follow from small trees.

The phase is given in units of 1/242; take its square root in units of the square root of the least order. The formula holds from the listed phase to the next (the last row ends at phase 4158). It is attained as an infimum after widening, not at a fixed root with bounded product stock.

| First phase k | Exact length at distance d |
|--:|:--|
| 792 | 10d |
| 2016 | 8d + P |
| 2376 | 6d + 2P |
| 2772 | 5d + Q + P |
| 3024 | 4d + S + P |
| 3168 | 3d + S + Q |
| 3432 | d + S + Q + P |
| 3872 | S + R + P |

Here P=ceil(3d/2); Q=2d+(d mod 2); S=3d except S=4 for d=1; R=5d/2 if d is even and (5d+3)/2 if d is odd. For example at phase 2376, an odd target needs **9d+1**, although the fractional bound 9d is already an integer. At phase 3872 it needs **7d+2** for odd d≥3.

## Graph interpretation

Fix a common root vertex. A singleton mask puts an edge from its site to the root; a pair mask puts an edge between its sites. Edge multiplicity is the number of distinct products with that mask. Hamming distance is the smallest nonzero site cut (the root stays outside). Up to phase 3872 the admitted masks are singletons and the following successively admitted pairs:
```
phase : mask (sites)
2016  : 144  (4,7)
2376  : 520  (3,9)
2772  : 18   (1,4)
3024  : 80   (4,6)
3168  : 768  (8,9)
3432  : 36   (2,5)
3872  : 257  (0,8)
```
The site components add independently; restricting differences to each component is necessary, and a difference across several components adds their cuts. There are only five component types: an isolated vertex, one pair, a three-vertex path, a star with three leaves, and a four-vertex path. The following proofs give all their exact integer costs.

* **Isolated vertex:** d copies. **One pair:** the three cuts each see two of three edge types, giving ceil(3d/2), attained by balancing their multiplicities.
* **Three-vertex path:** two leaves L,R connect to the center, and all three connect to the root. The two leaf cuts force at least 2d total. Equality leaves no center-root edge and makes each leaf degree exactly d. The center cut and its complement among the sites then force total root degree d, and the two center-plus-leaf cuts force each leaf-root multiplicity to be d/2. Even d attains this. At d=2k+1 set the leaf-root weights to k, the leaf-center weights to k+1, and center-root to 1, attaining 2d+1.
* **Three-leaf star:** three leaf cuts force 3d. At d≥2 put floor(d/2) on each leaf-root edge and ceil(d/2) on each leaf-center edge. Leaves have degree d; a cut containing the center has size at least 3 floor(d/2)≥d. At d=1, injectivity needs four edges, and a spanning tree suffices.
* **Four-vertex path:** its four nodes and root give a five-cycle, with two extra root spokes to the interior vertices. The five cuts obtained by taking one end vertex twice, then the three intervals from pairs of the other three cycle edges, charge each cycle edge twice, omit the interior spoke closest to that end, and charge the other spoke twice. Use either end. Thus 2(n−x)≥5d separately for each of the two interior-spoke counts x. At n=ceil(5d/2) both spokes must vanish. The remaining cycle needs every pair of edge weights to sum to at least d. For even d all five weights d/2 work. For odd d=2k+1 the cheapest is one weight k and four weights k+1 (a smaller minimum forces all four others higher). This realizes (5d+3)/2. Consequently the extra spokes cannot remove the odd one-cell penalty.

All multiplicities are realizable as distinct physical products using the [open-strip widened factorization](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md). This covers integer distances through the first path-four phase, not the higher-aperture parity cases with larger components or triple masks.
