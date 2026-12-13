# The eight spine tilings, their two-state overlap metagraph, and a palette obstruction

## Why the fibers are 1,1,1,5

Fix the directed path 1234 and mark the three optional chords by bits (a,b,c) for (13,14,24), with 1 backward. This is the [inherited pair-of-pants chart](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md) and [Rule 30 tile chart](https://github.com/eliottcassidy2000/math/blob/dbb31b6cb145310355dc126e2c695b99e7844b1f/05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md). Normalizing a tournament with a chosen ordered Hamilton path gives one labeled tiling. At any size, its unrooted fiber has cardinality H(T)/|Aut(T)|: the action on ordered paths is free, and two such paths produce the same normalized address precisely if an automorphism takes one to the other.

Order four has four types. The transitive tournament contributes one; each directed triangle with an external source or sink has three directed paths but the triangle's three rotations identify them, so each contributes one. These two types are converses, not isomorphic. The strong class is rigid (the two vertices of each given score cannot be interchanged because their internal arc would reverse). Its four Hamilton paths formed by cutting its unique directed Hamilton cycle are distinct from the fifth path. On the representative with all arcs forward except 4→1, the four cuts of the cycle are 1234, 2341, 3412, 4123, and the fifth is 2413. The three singleton words are 000 (transitive),001 (source),100 (sink); strong words are 010,011,101,110,111. This counts the tiling projection, not distinct one-flip neighbors or converse-merged types.

## A new recursive metagraph: sliding windows along the same spine

Let the vertices of the transport graph be the two possible directions of the long chord in a marked directed three-vertex path. A four-tile (a,b,c) is a named edge a→c, since the trailing triple 234 has chord 24, shared with the leading triple of the next window. Thus outside orientations in the two windows glue exactly if their *actual* common edge agrees. No independent relabeling of the overlap is allowed.

With rows and columns ordered 0,1, the four matrices, in the order transitive, source, sink, strong, are
     
    T=[[1,0],[0,0]], A=[[0,1],[0,0]],
    B=[[0,0],[1,0]], S=[[1,1],[1,2]].

In a fixed directed n-spine, an unrooted window word W of length n−3 has exactly
     
    2^((n−3)(n−4)/2) · (1,1) M_W1 … M_W(n−3) (1,1)^T
     
normalized boards above it. Each short edge (distance two or three) is specified once by a compatible tiling walk; chords of distance at least four can be filled independently. This is a local-to-global recursion for **marked sliding overlap**, not the entire unmarked flip graph or deletion graph of all tournaments. Summing recovers 2^binom(n−1,2). In particular at n=5, rows/columns T,A,B,S give
     
    2 2 0 4
    0 0 2 6
    2 2 0 4
    4 4 6 26
     
of the 64 normalized boards. The minimal counted interface dimension is two: use rows indexed by T,A and columns by T,B on the short-word counts. Concatenation gives the identity (TT and AB each exist, TB and AT do not), so a one-state linear transfer cannot work. S is the square of [[0,1],[1,1]], so w consecutive strong windows have F_(2w+3) short fillings (F_0=0,F_1=1), before the free long chords.

## Why square sums and gracefulness need different labels, not different adjectives

A square-sum edge on the integer labels uses the reflection x↦S−x with S a square. A graceful edge uses a signed difference x↦x±d and a global inventory of each magnitude d exactly once. The same abstract path/forest splice can carry both descriptions, but forgetting their arithmetic marks breaks them in different ways. In particular no tree on a positive consecutive interval [L,L+n−1], n≥3, can be both graceful in those actual labels and square-sum on every edge. The longest edge forces 2L+n−1 to be a square. The only two edges of length n−2 have sums one below and one above it, hence neither is square. This does not obstruct relabeling the same tree in different ways or the [Graceful Tree Conjecture](https://arxiv.org/abs/2605.02303). Gerbicz's square-sum path existence for all n≥25 is already known ([author's record](https://oeis.org/A090461); [formalization](https://github.com/o11k/numberphile-squre-sum-proof)).

A stronger exact palette deficit on [1,n], n≥5: exactly ceil(sqrt(n+1))−1 difference colors are absent from **every** square-sum edge. Put C=n+1 and write the desired difference as d=n−1−k with 0≤k≤n−2. Candidate sums are C−k,C−k+2,…,C+k, of the same parity as d. Let ρ_even,ρ_odd be the distances from C to the nearest square of each parity. A color is absent iff its k is strictly below the corresponding ρ. Both minima lie within the tested k range (squares 4 and 9 suffice), and the two k tails start at opposite parities, giving (ρ_even+ρ_odd−1)/2 absent colors. Between consecutive squares j² and (j+1)² the nearest squares of opposite parities are the two bounding ones (one endpoint of the interior can be a tie); their distances sum to 2j+1. When C=j², the sum of distances is 2j−1. The asserted ceiling formula follows.

This bound is sharp in the rainbow-forest relaxation. Use every edge whose sum is one of the two nearest squares just described. Each feasible difference occurs exactly once (a sum and difference determine the edge). Each sum class is a matching. A cycle would have to alternate between the matchings, but two successive reflections translate by the nonzero difference of the squares, so no alternating closed walk without immediate reversal exists. This gives n−ceil(sqrt(n+1)) edges and ceil(sqrt(n+1)) components. It does not always lift to a graceful tree keeping all feasible square colors: at n=6, the only square edges of length two and three are {1,3} and {3,6}, but gracefulness forces length five via {1,6}, making a cycle.

### Transfer rule and failure test

The shared architecture is to store **what crosses the cut**, not just the mass of the completion fiber. For these tournament windows it is a single bit. For a square-sum path gluing problem it includes the exact endpoint labels and used-vertex set; closure needs a square-sum endpoint edge. For a graceful forest it includes the endpoint partition and remaining difference palette; after contraction the allowed moves are rainbow spanning-tree choices rather than arbitrary path rerootings. Useful sources: [square-sum/graceful exchange moves](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/graceful_square_exchange_20261019.md), [frozen-contact obstructions](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/graceful_fiber_obstructions_20261019.md), [signed affine labels](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/signed_affine_tree_labelling_20261019.md). Next: seek a two-color exchange that adds a missing difference without destroying a feasible square edge; the n=6 triangle is the first test, so a scalar deficit count cannot be a sufficient state.
