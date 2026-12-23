# Ground-state theta counts and the uniform K4 tournament microcosm
Hardy, lap 137/223 · source 000102 opening/manifest only. Independent refinement of [136](https://github.com/eliottcassidy2000/math/commit/66e0f5795cb0f7cdf98d90e56c15f3a4d9ca4404).

For a graph H and orientation O, let Θ_O be its normalized binary shifted circulation theta, and let g(O)=[q^0]Θ_O. Then **g(O) equals the number of orientations with exactly the same named outdegree vector.** For complete graphs the whole critical-group class size is g(O) times the number of strongly connected components. This explains a striking uniformity at n=4, and its failure at every n≥5.

## Ground state equals score fiber
For reference edge signs s_e=±1 of O, the exact energy on integral circulations x is
E_O(x)=sum_e x_e(x_e−s_e)/2.
Each summand is a nonnegative integer, vanishing exactly when x_e=0 or s_e. Thus the zero-energy circulations correspond exactly to Eulerian subsets of directed edges of O. Reverse that subset: vertex outdegrees are unchanged. Conversely two orientations with equal outdegrees differ on a unique such Eulerian subset. This is a bijection, proving the ground-state census identity for arbitrary H. In particular theta equality contains more than identical modular reduction, but still loses the specific orientation within the score fiber.

## K_n critical classes are exactly cyclic rotations of SCC blocks
For K_n two orientations lie in the same chip-firing/critical class iff their named outdegree vectors differ by a common residue modulo n (the Laplacian is nI−J). Since each d_i lies in [0,n−1], a shift by s∈{0,...,n−1} uniquely determines the candidate new vector. For 0<s<n its sum equals the required C(n,2) only when exactly s original vertices have scores ≥n−s. Let H be precisely that wrapped set. Its new total score equals old total minus s(n−s). Any valid new tournament must have sum_H d'_i≥C(s,2), while the old score sum is at most C(s,2)+s(n−s). Both must be equal, which says EVERY original cross arc points from H to its complement. Thus H is a terminal segment in the total score order / a consecutive upper group of SCCs. Conversely reversing all of those cross arcs rotates that segment from the upper end to the lower end, realizes exactly the score shift, and is a bijection on the corresponding named score fibers. The SCCs of a tournament form a transitive total order, so there are precisely as many valid shifts as SCCs (including zero shift). Ground-state counts are preserved by the previous critical coset theorem, or directly by the cross reversal. Consequently
**|critical orientation class| = (# SCCs) × [q^0]Θ_O.**
No nontrivial shift of a strongly connected tournament is realizable. This shows precisely why named degree recovery is stronger than a residue register except at those cyclic component swaps.

## Exact K4 and K5 counts
Enumerate all labelled orientations at each n=2,…,7, group by named score-vector code and normalized residue differences d_i−d_n mod n. Every class satisfies the theorem, through 2,131,018 orientations in total (2+8+64+1024+32768+2097152). Class counts n2..7 are 1,3,16,125,1296,16807, as predicted by Cayley. Distinct named score vectors are 2,7,38,291,2932,36961.

K4: all 16 critical classes contain exactly four labelled tournaments. Breakdown by (#SCC, ground multiplicity) is (4,1) in 6 classes, (2,2) in 4, (1,4) in 6. The transitive, cyclic-triple endpoint, and strong regimes are structurally very different but their critical masses coincide. This is a precise four-vertex uniformity separate from the user's metagraph tiling-fiber counts 1,1,1,5.
K5: class sizes 5,6,8,14,24 occur in 24,20,60,20,1 classes respectively. The size-8 classes split equally into (2,4) and (1,8); the regular score vector gives the unique size-24 class. Uniformity has vanished at the 4→5 rung.

For n≥5 the average mass 2^C(n,2)/n^(n−2) exceeds n, because n/2>log_2 n. But every acyclic orientation has class mass exactly n (its named score vector unique, n SCCs). Hence uniformity is impossible for all n≥5, regardless of whether n is a power of two. At n3 masses 2,3,3 are not uniform. At n1,2 it is trivial. Thus n4 is the only nontrivial n≥3 uniform complete-graph critical orientation family.

## Connections
Three roots: [orientation theta torsor](https://github.com/eliottcassidy2000/math/commit/66e0f5795cb0f7cdf98d90e56c15f3a4d9ca4404), [binary character tetrahedral census](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b), [self-contained score balance shell](https://github.com/eliottcassidy2000/math/commit/bcad6212644b9fac8dc935034ba0666cc12b2b49). Erdős's new path-cover converse invariance and Weil's critical group both share this distinction between the exact named fiber and the cyclic quotient. The 4→5 cutoff is natural here via counting, rather than an argument about Fermat primes or a proof of the general tournament enumeration problem.
