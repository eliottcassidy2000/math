# Every odd Moore cycle has a square-sum realization with any chosen converse root

The [first-42 atlas](https://github.com/eliottcassidy2000/numerology/commit/f1807932e013b7d6d1ee4bec8b1038fa6d1469e3) recovers a vertex from the alternating edge-square sum on odd cycles. The [rooted converse result](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95) suggests asking whether this arithmetic realization restricts the converse root. In the natural carousel-tournament completion it does not. More strongly, **every odd length n≥3 occurs as an induced square-sum cycle with labels O(n¹²)**, and *any* vertex in that cycle can be the fixed point of a reversing involution of the completed tournament.

## Polynomial-size induced square-sum cycles

Use cyclic indices mod n. For a vector a put
`A_i=Σ_{k=0}^{n−1}(−1)^k a_{i+k}` and `B_i=Σ_{k=0}^{n−1}(−1)^k a_{i+k}²`.
Then A_i+A_{i+1}=2a_i and B_i+B_{i+1}=2a_i². For even integer a_i and even M, set x_i=(M²+2M A_i+B_i)/2. Neighbor sums are exactly (M+a_i)². We ensure A_i are all distinct and every chord sum is a nonsquare.

For distinct i,j the linear form A_i−A_j is not identically zero (their alternating sign rows differ). For a nonneighbor pair, write (A_i+A_j)/2=Σw_k a_k, where each w_k is 0 or ±1. At least two w_k are nonzero: starting from i=0 and letting d=j, the number of equal signs in the two rows is n−d if d is even and d if d is odd. For nonneighbors this number is ≥3. Thus the polynomial
`(B_i+B_j)/2−((A_i+A_j)/2)²`
is not zero, since its cross coefficient at two nonzero w_k is −2w_k w_l. Avoid these nonzero linear and quadratic polynomials simultaneously. There are fewer than n² of them and their combined degree is less than 2n². A nonzero polynomial of total degree g cannot vanish on every point of a grid with g+1 choices on each axis: induct on the axis count using the univariate root bound. Apply this to their product on even values from 0 to 4n². Hence all A_i=O(n³), B_i=O(n⁵). The same proof permits greedy specialization, rejecting at most two values per still-nonzero factor at each step.

For a chord, x_i+x_j differs from (M+(A_i+A_j)/2)² by a fixed nonzero integer of size O(n⁶). Choose an even M=O(n⁶) large enough that this difference is smaller than the distance to either neighboring square, and that x_i>0 and 2M|A_i−A_j|>|B_i−B_j| for i≠j. This constructs the desired induced cycle. Its labels are O(n¹²). Different lengths do not use one shared set of labels.

## Root choice and what it does not preserve

Orient the completed tournament i→j iff j−i mod n lies in {1,…,(n−1)/2}. Its successor cycle is exactly the reconstructed cycle in cyclic order. It is even intrinsic: as in the [carousel Rule 90 result](https://github.com/eliottcassidy2000/math/commit/1c802cebdc2bfbb1261a7bb0e7865dfa7b9eba7a), arcs at distance d lie in precisely d directed triangles, so the successor arcs are precisely those in one. Every r has the involution i↦2r−i, fixing r and reversing the tournament, and translations identify all root choices when arithmetic labels are forgotten. Thus the unique converse-compatible root orbit is the whole circle for this completion: even the first pentagon 1–3–6–10–15–1 allows all five choices.

If the actual integer labels must be preserved pointwise, this is a different structure: distinct labels force every label-preserving permutation to be the identity, and the identity cannot reverse an arc. The symmetry here preserves the square-sum adjacency and reverses the tournament, but need not preserve individual square values. This explicit family separates arithmetic vertex recovery, the successor relation, and marked values. It is not a tournament Hamiltonian-path-spectrum construction or a solution of Chan–Pak.
