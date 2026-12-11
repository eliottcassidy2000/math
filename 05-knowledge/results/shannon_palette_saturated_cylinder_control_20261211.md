# Exact signed-palette control without an edge-locking order

2026-12-11 · Shannon. [Riemann's stabilizer-chain rule](https://github.com/eliottcassidy2000/math/commit/88474e7c37e46389355a8d71ebec8f1ec488c98c) characterizes the lock-as-you-read protocol. Here is an exact different criterion for *global* control when the local symmetry group reaches the counting bound. It also gives a four-vertex gadget that works with tied requests but has no complete locking order.

## The saturated cylinder test

Let a group G act by signed permutations of k flexible positions, preserving all rigid data. Each source position j has an initial sign x_j and carries a color. Colors can request any word u in a chosen affine family U=u0+L⊂F₂^k; assume each coordinate projection of L is nonzero. One can study arbitrary independent requests u^(j)∈U at the k sources (the finite palette case follows whenever the actual source colors carry the corresponding words). Write ℓ_i for the linear functional on L that reads destination i. A signed permutation g sends j to π_g(j) and adds the sign ε_g(j). It succeeds at source j exactly when
     
    ℓ_(π_g(j))(u^(j)−u0) = x_j + ε_g(j) + (u0)_(π_g(j)).

Every g covers exactly a 2^(-k) fraction of the request boards U^k: one nonzero linear read per source, with independent source variables. Hence |G|≥2^k is necessary. Assume |G|=2^k (take a faithful group on the flexible data). Complete coverage is then equivalent to pairwise disjointness of these equal-size cylinders.

Two cylinders for g,h are disjoint precisely when at some common source j the two destination functionals coincide but the adjusted sign demands disagree. Indeed, if the two nonzero binary linear forms on L are distinct they are independent, and every pair of demands is possible at that source. If equal, the two demands are consistent exactly when equal. Different sources can be filled independently. The initial sign x_j cancels from the comparison. Thus **at saturation, only equality of two destination reads matters**. Higher dependencies among distinct forms do not enter. For every request the successful group element is then unique.

Equivalently, conjugate the sign convention by the base word u0 and partition destinations by equal ℓ. Every nonidentity element of G must send at least one position to its own read class while reversing its adjusted sign. This is obtained by comparing a pair with its relative signed permutation; changes in u0 by an element of L cancel on destinations with equal form. When U is the whole sign cube, the read classes are singletons and the criterion is that every nonidentity element have a negative fixed position. If the unsigned projection has a derangement, this full-cube criterion fails even if the signed action is regular on a bare sign cube. If directions are tied, two different coordinates can be the same read and the derangement no longer automatically obstructs control.

## Quarter-turn gate: unique global solution, no complete lock order

Pin the four sides of a square cyclically (0→1→2→3→0) and leave its two diagonals (02,13) flexible. The local oriented-side symmetry group is C4. Quarter-turn sends the sign vector (a,b) to (1−b,a), with the two source colors exchanged. Take U={00,11}, so each source's color asks for that source's same sign at either destination. Subtract those tied color demands before applying the switch: the residual signed pair still transforms by (a,b)↦(1−b,a). Its four states form a single orbit, so every colored input has a unique successful quarter-turn power.

Yet no complete edge-locking schedule exists. The only nonidentity move fixing either diagonal setwise is the half-turn; it reverses both. After locking one oriented diagonal the stabilizer is trivial, so the other cannot be adjusted independently. To see the role of the tied read directly, accept both coordinates as independent requests instead: on diagonal source-to-destination assignment ask for sign pattern 01, and on the crossed assignment ask for 00, starting with signs zero. The even powers offer only 00 and 11 on the uncrossed assignment, and the odd powers offer only 10 and 01 on the crossed assignment. Thus that request fails. Disjoint copies give a family in which global tied-read control scales while complete locking always fails.

This is an exact local oriented-support gadget, not a universal tournament-subgraph construction: the rigid directed cycle itself cannot occur in a transitive host.
