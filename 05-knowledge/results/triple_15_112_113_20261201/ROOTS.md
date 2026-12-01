# Reading the sides in the 240 roots of E8

The perimeter of the triangle is 240. There is a construction that distinguishes each side inside this 240-element set. It requires a choice of eight coordinate axes, their positive directions, and labels on the axes. The previous atlas gives the integer/half-integer split and the Hamming-code background. [128 atlas](../one_twenty_eight_atlas_balance_gold_20261014.md) · [Fano sign gauges](../creation_fano_20260925.md) · [Nebe and Sloane, E8 from the extended Hamming code](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/E8_code.html)

**PROVED, marked root system.** In the usual Euclidean coordinates there are 112 roots of the form ±e_i ±e_j, and 128 of the form (±½,…,±½) with an even number of minus signs. Label the axes by the eight vectors of F₂³. The minus positions of a half-root give an even subset S. Its syndrome is the sum of the labels in S over F₂³. The map to syndromes is onto since every nonzero label v is the syndrome of {0,v}. Its zero fiber is the extended Hamming code of size 16.

| Root class | Count |
|---|---:|
| Half-roots with nonempty zero-syndrome minus set | 15 |
| Integer roots | 112 |
| Half-roots with nonzero syndrome, together with the all-positive half-root | 113 |

The middle class has 28 supports and four sign choices each. The last class has seven nonzero syndromes of size 16 and the one distinguished half-root. The first consists of the 14 affine planes in F₂³ and the whole space. Within the middle class, labeling support {u,v} by u+v also gives 16 roots per nonzero label. The table is invariant under affine relabelings of the eight axes. Moving the distinguished positive directions can change it.

## Why the masses 7/15 and 8/15 occur

**PROVED.** There is an explicit subgroup of root symmetries with seven free orbits on the integer roots and eight on the half-roots. Use the generalized quaternion group Q₁₆ with elements aⁱbʲ, 0≤i<8, 0≤j<2, satisfying a⁸=1, b²=a⁴=z and ba=a⁻¹b. Its eight cosets modulo {1,z} index axes. Left translation permutes axes, with a negative sign when the representative differs by z. Thus z acts as −I.

Every nonidentity element has a power equal to z, so fixes no nonzero vector. An element of order 2m has 8/m cycles of axes, each with negative sign product since its mth power is z. Here m=1,2,4, so 8/m is even. The total number of sign changes is even. This proves preservation of both root classes, and division by 16 gives the asserted orbits. Their masses agree exactly with the actual order-four tournament guard masses that produced this triangle earlier. Both constructions supply the same rational weights. An equivalence of the two group actions would require additional data. [Guard computation, §5](../native_guard_moves_farey_20261023/farey/FAREY_MASSES_AND_NATIVE_CONDUCTANCE.md)

## Connecting the 112 integer roots to the graph

Distinguish the eighth axis. The radius-two Lee ball in seven axes (integer vectors of sum of absolute coordinates at most two) contains the origin and 112 other points. The 84 vectors ±e_i ±e_j on two different axes map to themselves. Send s e_i to s(e_i+e₈) and 2s e_i to s(e_i−e₈) for signs s. These are the remaining 28 integer roots, each exactly once. This explicit antipodal bijection extends by 0 to identify the pointed sets of size 113. The dimension–radius exchange and reduction maps in the graph report continue it to the 113-vertex circulant and a ball in the finite unit-distance graph. The maps preserve different observables. For example, those two graph balls have respectively four and fourteen neighbors at the origin. [Lee balls and the graph proof](LEE.md)

Run `python3 eight.py` in this directory to reconstruct and check all 240 roots, the free orbit sizes and both label counts.
