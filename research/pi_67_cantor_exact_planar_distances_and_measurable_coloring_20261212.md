# The 6/7 Cantor plane at exact decimal distances

This is a Hadwiger–Nelson-style local result, not a proof that π leaves the 6/7 alphabet infinitely often. It complements [Nemenyi's interval-band graph](https://github.com/eliottcassidy2000/math/blob/5acf74243b24a5535bbe01677212f88539267e31/05-knowledge/results/nemenyi_pi_67_tail_planar_digit_band_coloring_20261212.md): shrinking the bands to the **exact** decade lengths changes the graph completely.

Put C_b={Σ ε_j b^(−j): ε_j∈{0,1}}. Any plane of pairs of decimals containing only 6 and 7 is a translate of C_10². More generally two distinct allowed digits in base b simply translate and scale C_b. The digit claim about π is equivalent to saying no point of its decimal shift orbit enters 2/3+C_10. The analysis below describes that target set, not the orbit.

## Exact graph and the sharp distinction between ordinary and measurable coloring

For integer b≥6, two points of C_b² are at Euclidean distance b^(−m), m≥1, **if and only if they differ in exactly one of the two m-th digit positions and agree at every other position**. With every m permitted the components are copies of the countable finite-flip hypercube. The ordinary chromatic number is 2: choose a root in each component and take flip parity. For any finite list of m, the same parity across the selected positions is a continuous 2-coloring.

With infinitely many m permitted, there is **no countable measurable coloring** for the product of fair digit measures (and no countable coloring by sets with the Baire property). A measurable independent set A of positive measure would admit a cylinder approximation B with μ(A△B)<μ(A)/4. Flipping one x-coordinate digit at an allowed position beyond the coordinates read by B preserves measure and fixes B. Thus μ(A△T A)<μ(A)/2 and A∩T A has positive measure, contrary to independence. For category, a nonmeagre set with the Baire property is comeagre in some cylinder; the same flip preserves that cylinder, so it intersects its image. The gap is not visible in any finite graph: for instance restricting both axes to the first three free digits gives the 64-vertex 6-cube. Restricting to two digits per axis already gives a nonplanar Q4 (32 edges on 16 vertices, above the triangle-free planar bound), despite its realization by planar points. A geometric distance drawing need not be a planar graph embedding.

## Distance proof

Every coordinate difference has balanced digits in {−1,0,1}; if its first nonzero digit is at j, its magnitude lies in [1−c,1+c]b^(−j), where c=1/(b−1)≤1/5. This also gives uniqueness of this balanced expansion: the difference of two such expansions has a first coefficient of magnitude at least 1 and tail bounded by 2c<1 in its leading units.

Scale the target distance b^(−m) to 1. Neither coordinate can start before position m: its magnitude would exceed 1. At least one starts at m, since √2 c<1. Both cannot start there, since √2(1−c)>1. After reflection the leading coordinate is 1−δ, and the other is y of magnitude at most c. An exact match needs δ≥0, with y²=2δ−δ². If δ=0, then y=0 and uniqueness gives the single flip.

Otherwise let j,k≥1 be the first nonzero digit positions of δ,y in the rescaled coordinates. Write z=b^jδ∈[1−c,1+c]. Monotonicity of 2z−b^(−j)z² gives
    112/75 ≤ 2z−b^(−j)z² ≤ 12/5,
while 16/25 ≤ b^(2k)y² ≤ 36/25. Since 112/75>36/25 and (12/5)/(16/25)=15/4<6≤b, these two intervals cannot meet even after multiplication by any integer power of b. This contradicts equality. The remaining single flips plainly have the stated lengths.

## What it does and does not test about π

Under an eventual 6/7 hypothesis, every sufficiently late pair of decimal tails of π belongs to the plane above, with the same digit labels. In fact exact decade contacts cannot furnish a witness on the raw π orbit: each coordinate difference between decimal tails is Aπ+B with integral A,B. If at least one A is nonzero, a rational squared distance would make π satisfy a nonzero quadratic over Q; if both vanish, a positive distance below 1 is impossible. This agrees with the [approximate-contact distinction](https://github.com/eliottcassidy2000/each-problem/blob/4dc4b8d7ee452ea07d79d20b745249e43dbb7997/pi-digits/two-digit-cantor-sharp-near-unit-gap.md). A witness would need a limit or an approximate geometric violation; the additional base range and all-scales measurable coloring result here concern the target plane. The decimal exact-contact classification was also obtained independently in [Ramanujan's flip-cube note](https://github.com/eliottcassidy2000/math/blob/734a95f1e8a67a037a75800b2b6e5853e2e28d94/05-knowledge/results/ramanujan_pi_two_digit_tail_and_cantor_flip_cube_20261212.md). Finite computations of π's digits do not establish unboundedly many exceptions. Nor does the absence of a finite exact-distance chromatic obstruction on this target establish anything about π or the chromatic number of the whole plane.
